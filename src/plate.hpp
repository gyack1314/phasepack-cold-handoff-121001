// 蓄冷板一维（厚度方向）焓法相变导热求解器。
// 有限体积、格心网格；时间方向 θ 格式（θ=1 全隐式，θ=0.5 Crank-Nicolson）；
// 每步以焓为未知量做阻尼牛顿迭代（三对角），对理想（锐界面）与过渡温区
// （糊状区）相变使用同一套 T(H) 分段线性求逆，保证守恒与稳健。
#pragma once
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

#include "enthalpy.hpp"

struct FaceBC {
    // 对流（给定膜系数与环境温度）或定温（Dirichlet）
    enum Kind { CONV, DIRICHLET } kind = CONV;
    double h = 0;       // W/(m^2·K)，对流时有效
    double temp = 0;    // °C，环境温度或壁面温度
    static FaceBC conv(double h_, double t_) { return FaceBC{CONV, h_, t_}; }
    static FaceBC dirichlet(double t_) { return FaceBC{DIRICHLET, 0.0, t_}; }
};

class PlateSim {
  public:
    PlateSim(Material mat, double thickness_m, int cells)
        : mat_(std::move(mat)), L_(thickness_m), n_(cells) {
        if (n_ < 4) throw std::runtime_error("单元数过少");
        dx_ = L_ / n_;
        H_.assign(n_, 0.0);
        T_.assign(n_, 0.0);
        k_.assign(n_, mat_.k_solid);
        dHdT_.assign(n_, 0.0);
    }

    int cells() const { return n_; }
    double dx() const { return dx_; }
    double time() const { return time_; }
    double thickness() const { return L_; }
    const Material& material() const { return mat_; }

    // 以温度剖面初始化（格心处取值）
    void set_temperature_profile(const std::vector<double>& t_cells) {
        if (static_cast<int>(t_cells.size()) != n_) throw std::runtime_error("初温剖面长度不符");
        for (int i = 0; i < n_; ++i) {
            T_[i] = t_cells[i];
            H_[i] = mat_.curve.H_of_T(t_cells[i]);
        }
        sync_props();
    }
    // 以焓剖面初始化（用于理想相变“整板液态”等 H(T) 多值情形）
    void set_enthalpy_profile(const std::vector<double>& h_cells) {
        if (static_cast<int>(h_cells.size()) != n_) throw std::runtime_error("初焓剖面长度不符");
        H_ = h_cells;
        for (int i = 0; i < n_; ++i) T_[i] = mat_.curve.T_of_H(H_[i]);
        sync_props();
    }

    const std::vector<double>& temperatures() const { return T_; }
    const std::vector<double>& enthalpies() const { return H_; }
    double temperature_at(double x_m) const {  // 线性插值
        double g = x_m / dx_ - 0.5;
        if (g <= 0) return T_.front();
        if (g >= n_ - 1) return T_.back();
        int i = static_cast<int>(g);
        double f = g - i;
        return T_[i] * (1 - f) + T_[i + 1] * f;
    }
    double surface_T_left() const { return T_.front(); }   // 格心即近表测点（dx/2 处）
    double surface_T_right() const { return T_.back(); }

    // 推进一个时间步；theta=1 全隐式。返回实际使用的 dt（即入参）。
    double step(double dt, const FaceBC& left, const FaceBC& right, double theta = 1.0) {
        // 保存旧值
        H_old_ = H_;
        T_old_ = T_;
        // 旧通量散度（θ≠1 时需要显式部分）
        if (theta < 1.0) flux_div(left, right, T_, k_, F_old_);

        // 牛顿迭代（阻尼）
        for (int iter = 0; iter < 60; ++iter) {
            // 残差 F_i = rho (H_i - H_old_i)/dt - theta*Phi(T)_i - (1-theta)*F_old_i
            flux_div(left, right, T_, k_, F_);
            double max_res = 0;
            for (int i = 0; i < n_; ++i) {
                R_[i] = mat_.rho * (H_[i] - H_old_[i]) / dt - theta * F_[i] - (1 - theta) * F_old_[i];
                max_res = std::max(max_res, std::fabs(R_[i]));
            }
            if (max_res * dt / mat_.rho < 1e-7) break;  // 焓残差 < 1e-7 J/kg，收敛
            // 组装三对角雅可比并求解 J·delta = -R（解写回 R_）
            build_jacobian(dt, theta, left, right);
            thomas(lo_, dg_, up_, R_);
            for (int i = 0; i < n_; ++i) delta_[i] = -R_[i];
            // 阻尼：保证焓残差下降
            double alpha = 1.0;
            std::vector<double> H_trial = H_;
            for (int halve = 0; halve < 25; ++halve) {
                double res_trial = 0;
                for (int i = 0; i < n_; ++i) H_trial[i] = H_[i] + alpha * delta_[i];
                // 试算残差
                for (int i = 0; i < n_; ++i) T_trial_[i] = mat_.curve.T_of_H(H_trial[i]);
                for (int i = 0; i < n_; ++i) k_trial_[i] = mat_.k_of_H(H_trial[i]);
                flux_div(left, right, T_trial_, k_trial_, F_trial_);
                for (int i = 0; i < n_; ++i) {
                    double r = mat_.rho * (H_trial[i] - H_old_[i]) / dt - theta * F_trial_[i] -
                               (1 - theta) * F_old_[i];
                    res_trial = std::max(res_trial, std::fabs(r));
                }
                if (res_trial <= max_res || alpha < 1e-6) break;
                alpha *= 0.5;
            }
            bool done = true;
            for (int i = 0; i < n_; ++i) {
                H_[i] += alpha * delta_[i];
                if (std::fabs(alpha * delta_[i]) > 1e-7) done = false;
            }
            sync_props();
            if (done) break;
        }
        // 边界累计热流（θ 加权），用于焓账核对
        double ql_new = boundary_flux(left, 0, T_, k_);
        double qr_new = boundary_flux(right, n_ - 1, T_, k_);
        double ql_old = boundary_flux(left, 0, T_old_, k_);
        double qr_old = boundary_flux(right, n_ - 1, T_old_, k_);
        q_left_cum_ += dt * (theta * ql_new + (1 - theta) * ql_old);
        q_right_cum_ += dt * (theta * qr_new + (1 - theta) * qr_old);
        time_ += dt;
        return dt;
    }

    // 板内总焓（J/m^2）
    double enthalpy_total() const {
        double s = 0;
        for (double h : H_) s += h;
        return mat_.rho * dx_ * s;
    }
    double enthalpy_change() const {  // 相对上一步前的累计变化由调用方保存初值计算
        return enthalpy_total();
    }
    double q_left_cum() const { return q_left_cum_; }
    double q_right_cum() const { return q_right_cum_; }

    // 液相分数（按质量）
    double liquid_fraction() const {
        double s = 0;
        for (double h : H_) s += mat_.curve.lambda(h);
        return s / n_;
    }
    // 相变区位置：H = h_level 的所有穿越点（m，自第一物理面起）
    std::vector<double> crossings(double h_level) const {
        std::vector<double> out;
        for (int i = 0; i + 1 < n_; ++i) {
            double a = H_[i] - h_level, b = H_[i + 1] - h_level;
            if ((a < 0 && b > 0) || (a > 0 && b < 0)) {
                double f = a / (a - b);
                out.push_back(((i + 0.5) + f) * dx_);
            }
        }
        return out;
    }
    // 固相线/液相线穿越位置（mm）
    std::vector<double> solidus_crossings_mm() const {
        return crossings_mm(mat_.curve.h_solidus);
    }
    std::vector<double> liquidus_crossings_mm() const {
        return crossings_mm(mat_.curve.h_liquidus);
    }
    // 可用蓄冷量（J/m^2）：升温至 t_limit 整板可吸收的热量
    double usable_cold(double t_limit) const {
        double h_lim = mat_.curve.H_of_T(t_limit);
        double s = 0;
        for (double h : H_) s += (h_lim - h);
        return mat_.rho * dx_ * s;
    }

  private:
    Material mat_;
    double L_;
    int n_;
    double dx_ = 0;
    double time_ = 0;
    std::vector<double> H_, T_, k_, dHdT_;
    std::vector<double> H_old_, T_old_, F_old_, F_, R_, delta_;
    std::vector<double> H_trial_, T_trial_, k_trial_, F_trial_;
    std::vector<double> lo_, dg_, up_;
    double q_left_cum_ = 0, q_right_cum_ = 0;

    void sync_props() {
        if (static_cast<int>(R_.size()) != n_) {
            H_old_.resize(n_); T_old_.resize(n_); F_old_.resize(n_);
            F_.resize(n_); R_.resize(n_); delta_.resize(n_);
            H_trial_.resize(n_); T_trial_.resize(n_); k_trial_.resize(n_); F_trial_.resize(n_);
            lo_.resize(n_); dg_.resize(n_); up_.resize(n_);
        }
        for (int i = 0; i < n_; ++i) {
            T_[i] = mat_.curve.T_of_H(H_[i]);
            k_[i] = mat_.k_of_H(H_[i]);
            dHdT_[i] = mat_.curve.dT_dH(H_[i]);  // 注意：存的是 dT/dH
        }
    }

    static double harmonic(double a, double b) { return 2.0 * a * b / (a + b); }

    // 边界进入板内的热流密度 W/m^2（正值表示热量进入板）
    double boundary_flux(const FaceBC& bc, int cell, const std::vector<double>& T,
                         const std::vector<double>& k) const {
        if (bc.kind == FaceBC::DIRICHLET) {
            return 2.0 * k[cell] * (bc.temp - T[cell]) / dx_;
        }
        double r_conv = 1.0 / bc.h;
        double r_cond = dx_ / (2.0 * k[cell]);
        return (bc.temp - T[cell]) / (r_conv + r_cond);
    }

    // 通量散度 Phi_i = (进入单元 i 的净热流)/dx（W/m^3）。
    // 内部界面：qr = k(T_{i+1}-T_i)/dx 为右侧进入，ql = k(T_i-T_{i-1})/dx 为左侧流出，
    // 故 Phi = (qr - ql)/dx。边界通量 boundary_flux 本身即“进入”约定，
    // 左边界须取负号以并入同一式。
    void flux_div(const FaceBC& left, const FaceBC& right, const std::vector<double>& T,
                  const std::vector<double>& k, std::vector<double>& out) const {
        if (static_cast<int>(out.size()) != n_) out.resize(n_);
        for (int i = 0; i < n_; ++i) {
            double qr = (i + 1 < n_) ? harmonic(k[i], k[i + 1]) * (T[i + 1] - T[i]) / dx_
                                     : boundary_flux(right, i, T, k);
            double ql = (i > 0) ? harmonic(k[i], k[i - 1]) * (T[i] - T[i - 1]) / dx_
                                : -boundary_flux(left, i, T, k);
            out[i] = (qr - ql) / dx_;
        }
    }

    // 雅可比：J_ii = rho/dt - theta*dPhi_i/dH_i；非对角类似（忽略 dk/dH，拟牛顿）
    void build_jacobian(double dt, double theta, const FaceBC& left, const FaceBC& right) {
        for (int i = 0; i < n_; ++i) {
            double dT_dH_i = dHdT_[i];
            double diag = mat_.rho / dt;
            double lower = 0, upper = 0;
            if (i + 1 < n_) {
                double kf = harmonic(k_[i], k_[i + 1]);
                upper = -theta * kf / (dx_ * dx_) * dHdT_[i + 1];
                diag += theta * kf / (dx_ * dx_) * dT_dH_i;
            } else {
                diag += theta * boundary_jac(right, i) / dx_ * dT_dH_i;
            }
            if (i > 0) {
                double kf = harmonic(k_[i], k_[i - 1]);
                lower = -theta * kf / (dx_ * dx_) * dHdT_[i - 1];
                diag += theta * kf / (dx_ * dx_) * dT_dH_i;
            } else {
                diag += theta * boundary_jac(left, i) / dx_ * dT_dH_i;
            }
            lo_[i] = lower;
            dg_[i] = diag;
            up_[i] = upper;
        }
    }
    double boundary_jac(const FaceBC& bc, int cell) const {
        if (bc.kind == FaceBC::DIRICHLET) return 2.0 * k_[cell] / dx_;
        return 1.0 / (1.0 / bc.h + dx_ / (2.0 * k_[cell]));
    }

    // Thomas 算法解三对角（lo, dg, up），右端 r 进、解出（就地）
    static void thomas(std::vector<double>& lo, std::vector<double>& dg, std::vector<double>& up,
                       std::vector<double>& r) {
        int n = static_cast<int>(r.size());
        for (int i = 1; i < n; ++i) {
            double w = lo[i] / dg[i - 1];
            dg[i] -= w * up[i - 1];
            r[i] -= w * r[i - 1];
        }
        r[n - 1] /= dg[n - 1];
        for (int i = n - 2; i >= 0; --i) r[i] = (r[i] - up[i] * r[i + 1]) / dg[i];
    }

    std::vector<double> crossings_mm(double h_level) const {
        std::vector<double> out;
        for (double x : crossings(h_level)) out.push_back(x * 1000.0);
        return out;
    }
};
