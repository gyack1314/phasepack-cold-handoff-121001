// 焓-温曲线与材料热物性。
// 曲线以 (H, T) 单调点对存储：T(H) 分段线性、连续；H(T) 为其反函数。
// 理想相变（标定样片）用同一形式表示：在熔点处 H 发生跳变，
// 即 T(H) 在潜热区间内斜率为 0（温度恒为熔点）。
#pragma once
#include <algorithm>
#include <stdexcept>
#include <vector>

struct EnthalpyCurve {
    std::vector<double> H;  // J/kg，严格递增
    std::vector<double> T;  // °C，非降
    double h_solidus = 0;   // 固相线焓（低于此值全为固相）
    double h_liquidus = 0;  // 液相线焓（高于此值全为液相）

    static EnthalpyCurve from_points(std::vector<double> h, std::vector<double> t,
                                     double h_sol, double h_liq) {
        if (h.size() != t.size() || h.size() < 2) throw std::runtime_error("焓曲线点数非法");
        for (std::size_t i = 1; i < h.size(); ++i) {
            if (!(h[i] > h[i - 1])) throw std::runtime_error("焓曲线 H 须严格递增");
            if (!(t[i] >= t[i - 1])) throw std::runtime_error("焓曲线 T 须非降");
        }
        EnthalpyCurve c;
        c.H = std::move(h);
        c.T = std::move(t);
        c.h_solidus = h_sol;
        c.h_liquidus = h_liq;
        return c;
    }

    // T(H)：分段线性插值；超出端点按端部斜率外延。
    double T_of_H(double h) const {
        const std::size_t n = H.size();
        if (h <= H.front()) return T.front() + (h - H.front()) * slope(0);
        if (h >= H.back()) return T.back() + (h - H.back()) * slope(n - 2);
        auto it = std::upper_bound(H.begin(), H.end(), h);
        std::size_t i = static_cast<std::size_t>(it - H.begin() - 1);
        return T[i] + (h - H[i]) * slope(i);
    }
    // H(T)：反查。若 T 落在跳变平台（理想相变熔点），取固相线焓（保守，不计潜热）。
    double H_of_T(double t) const {
        const std::size_t n = T.size();
        if (t <= T.front()) return H.front() + (t - T.front()) / slope(0);
        if (t >= T.back()) return H.back() + (t - T.back()) / slope(n - 2);
        for (std::size_t i = 0; i + 1 < n; ++i) {
            if (t >= T[i] && t <= T[i + 1]) {
                double m = slope(i);
                if (m <= 0) return H[i];  // 平台：返回区间下端焓
                return H[i] + (t - T[i]) / m;
            }
        }
        return H.back();
    }
    // dT/dH（分段常数；平台上为 0）
    double dT_dH(double h) const {
        const std::size_t n = H.size();
        if (h <= H.front()) return slope(0);
        if (h >= H.back()) return slope(n - 2);
        auto it = std::upper_bound(H.begin(), H.end(), h);
        std::size_t i = static_cast<std::size_t>(it - H.begin() - 1);
        if (i >= n - 1) i = n - 2;
        return slope(i);
    }
    // 液相分数 λ∈[0,1]
    double lambda(double h) const {
        if (h <= h_solidus) return 0.0;
        if (h >= h_liquidus) return 1.0;
        return (h - h_solidus) / (h_liquidus - h_solidus);
    }

  private:
    double slope(std::size_t i) const { return (T[i + 1] - T[i]) / (H[i + 1] - H[i]); }
};

struct Material {
    double rho = 879;      // kg/m^3
    double k_solid = 0.245;   // W/(m·K)
    double k_liquid = 0.166;  // W/(m·K)
    EnthalpyCurve curve;

    // 导热系数按液相分数加权
    double k_of_H(double h) const {
        double lam = curve.lambda(h);
        return (1.0 - lam) * k_solid + lam * k_liquid;
    }
};

// 由 station.json 的 [温度, 焓] 表构造（转为 (H,T) 单调点对）。
inline EnthalpyCurve curve_from_station_table(const std::vector<std::pair<double, double>>& t_h) {
    std::vector<double> h, t;
    for (const auto& [temp, ent] : t_h) {
        h.push_back(ent);
        t.push_back(temp);
    }
    // 固相线 -0.3°C（H=0），液相线 +0.3°C（H=187000）
    return EnthalpyCurve::from_points(h, t, 0.0, 187000.0);
}

// 标定样片：cp 常量、熔点 0°C 处潜热跳变的理想相变曲线。
inline EnthalpyCurve curve_ideal(double cp, double latent) {
    std::vector<double> h = {cp * (-100.0), 0.0, latent, latent + cp * 100.0};
    std::vector<double> t = {-100.0, 0.0, 0.0, 100.0};
    return EnthalpyCurve::from_points(h, t, 0.0, latent);
}
