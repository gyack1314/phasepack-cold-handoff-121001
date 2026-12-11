#include "verify.hpp"

#include <cmath>
#include <cstdio>
#include <map>
#include <vector>

#include "enthalpy.hpp"
#include "plate.hpp"
#include "util.hpp"

namespace {

// Neumann 锐界面相变精确解参数
struct Neumann {
    double lam;   // 界面常数
    double erfl;  // erf(lam)
    double alpha;
    double t_surface;  // 冷面温度（<0）
};

Neumann neumann_solve(double t_surface, double cp, double k, double latent, double rho) {
    double alpha = k / (rho * cp);
    double ste = cp * std::fabs(t_surface) / latent;
    double lo = 1e-12, hi = 3.0;
    for (int i = 0; i < 200; ++i) {
        double m = 0.5 * (lo + hi);
        if (m * std::exp(m * m) * std::erf(m) < ste / std::sqrt(M_PI))
            lo = m;
        else
            hi = m;
    }
    Neumann out;
    out.lam = 0.5 * (lo + hi);
    out.erfl = std::erf(out.lam);
    out.alpha = alpha;
    out.t_surface = t_surface;
    return out;
}

double neumann_front_mm(const Neumann& n, double t) {
    return 2.0 * n.lam * std::sqrt(n.alpha * t) * 1000.0;
}

struct PhaseCaseResult {
    double front_err_max_mm = 0;
    double profile_err_max = 0;
    double balance_rel = 0;
};

// 跑一个理想相变台架工况并与精确解/测线对比
PhaseCaseResult run_phase_case(const std::string& id, double face_c, double cp, double k,
                               double latent, double rho,
                               const std::map<std::string, std::map<std::pair<double, double>, double>>& ref,
                               int cells, double dt) {
    Material mat;
    mat.rho = rho;
    mat.k_solid = k;
    mat.k_liquid = k;  // 标定样片单一导热系数
    mat.curve = curve_ideal(cp, latent);
    PlateSim sim(mat, 0.06, cells);
    // 初始：0°C 全液态
    sim.set_enthalpy_profile(std::vector<double>(cells, latent));
    Neumann exact = neumann_solve(face_c, cp, k, latent, rho);

    const double t_end = 900.0;
    const double sample_times[] = {60, 160, 300, 600, 900};
    std::size_t next_sample = 0;
    PhaseCaseResult res;
    double e0 = sim.enthalpy_total();
    double t = 0;
    while (t < t_end - 1e-12) {
        double step = dt;
        if (next_sample < 5 && t + step > sample_times[next_sample] - 1e-12)
            step = sample_times[next_sample] - t;
        if (t + step > t_end) step = t_end - t;
        sim.step(step, FaceBC::dirichlet(face_c), FaceBC::dirichlet(0.0));
        t += step;
        if (next_sample < 5 && std::fabs(t - sample_times[next_sample]) < 1e-9) {
            double ts = sample_times[next_sample];
            // 相变面：H=固相线焓 的穿越位置 vs Neumann 前沿
            auto cross = sim.solidus_crossings_mm();
            double front_sim = cross.empty() ? 0.0 : cross.front();
            double front_exact = neumann_front_mm(exact, ts);
            res.front_err_max_mm = std::max(res.front_err_max_mm, std::fabs(front_sim - front_exact));
            // 测线对比（reference.csv 的该工况各采样点）
            auto itc = ref.find(id);
            if (itc != ref.end()) {
                for (const auto& [tx, val] : itc->second) {
                    if (std::fabs(tx.first - ts) > 1e-9) continue;
                    double t_sim = sim.temperature_at(tx.second / 1000.0);
                    res.profile_err_max = std::max(res.profile_err_max, std::fabs(t_sim - val));
                }
            }
            ++next_sample;
        }
    }
    // 焓账：|ΔE - ΣQ| / 可用蓄冷量（整板潜热）
    double e1 = sim.enthalpy_total();
    double q = sim.q_left_cum() + sim.q_right_cum();
    double usable = rho * 0.06 * latent;
    res.balance_rel = std::fabs((e1 - e0) - q) / usable;
    return res;
}

// 单相固态参考：精确解 T = -6 - 0.1 x_mm - 3 sin(pi x/L) exp(-alpha (pi/L)^2 t)
double solid_exact(double t, double x_mm, double alpha) {
    double L_m = 0.06;
    return -6.0 - 0.1 * x_mm -
           3.0 * std::sin(M_PI * x_mm / 60.0) * std::exp(-alpha * std::pow(M_PI / L_m, 2) * t);
}

double run_solid_case(int cells, double dt, double t_end, double alpha,
                      const std::map<std::pair<double, double>, double>* ref_points,
                      double* ref_err) {
    Material mat;
    mat.rho = 879;
    mat.k_solid = 0.245;
    mat.k_liquid = 0.166;
    mat.curve = curve_from_station_table({{-20, -40000}, {-10, -20000}, {-1, -2000}, {-0.3, 0},
                                          {0.3, 187000}, {1, 189000}, {10, 209000}});
    PlateSim sim(mat, 0.06, cells);
    std::vector<double> t0(cells);
    double dx_mm = 60.0 / cells;
    for (int i = 0; i < cells; ++i) t0[i] = solid_exact(0.0, (i + 0.5) * dx_mm, alpha);
    sim.set_temperature_profile(t0);
    double t = 0;
    while (t < t_end - 1e-12) {
        double step = std::min(dt, t_end - t);
        sim.step(step, FaceBC::dirichlet(-6.0), FaceBC::dirichlet(-12.0), 0.5);
        t += step;
    }
    // 与精确解在格心对比（L∞）
    double err = 0;
    for (int i = 0; i < cells; ++i) {
        double x_mm = (i + 0.5) * dx_mm;
        err = std::max(err, std::fabs(sim.temperatures()[i] - solid_exact(t_end, x_mm, alpha)));
    }
    if (ref_points && ref_err) {
        // 与 CSV 测点对比（t = t_end 时刻行）；两端面为 Dirichlet 边界值，直接以边界值计
        *ref_err = 0;
        for (const auto& [tx, val] : *ref_points) {
            if (std::fabs(tx.first - t_end) > 1e-9) continue;
            double sim_v;
            if (tx.second <= 0.0) sim_v = -6.0;
            else if (tx.second >= 60.0) sim_v = -12.0;
            else sim_v = sim.temperature_at(tx.second / 1000.0);
            *ref_err = std::max(*ref_err, std::fabs(sim_v - val));
        }
    }
    return err;
}

}  // namespace

int run_verify(const std::string& data_dir) {
    int failures = 0;
    std::printf("== 独立相变台架校验 ==\n");

    // 读取 reference.csv → ref[case][(time, location_mm)] = value
    std::map<std::string, std::map<std::pair<double, double>, double>> ref;
    {
        auto rows = read_csv(data_dir + "/reference.csv");
        for (std::size_t i = 1; i < rows.size(); ++i) {
            if (rows[i].size() < 4) continue;
            ref[rows[i][0]][{to_double(rows[i][1]), to_double(rows[i][2])}] = to_double(rows[i][3]);
        }
    }
    const double cp = 2000, k = 0.245, latent = 187000, rho = 879;

    for (const auto& [id, face] : {std::pair<std::string, double>{"chill-hard", -14.0},
                                   {"chill-soft", -6.0}}) {
        auto r = run_phase_case(id, face, cp, k, latent, rho, ref, 384, 0.5);
        bool ok_front = r.front_err_max_mm <= 0.8;
        bool ok_bal = r.balance_rel <= 0.01;
        std::printf("[%s] 相变面最大误差 = %.3f mm (限 0.8) %s; 剖面最大偏差 = %.4f K; "
                    "焓账差/可用蓄冷量 = %.3e (限 0.01) %s\n",
                    id.c_str(), r.front_err_max_mm, ok_front ? "PASS" : "FAIL",
                    r.profile_err_max, r.balance_rel, ok_bal ? "PASS" : "FAIL");
        if (!ok_front || !ok_bal) ++failures;
    }

    std::printf("== 光滑单相参考（双面不等温）==\n");
    // 读取 unequal-two-face-solid.csv
    std::map<std::pair<double, double>, double> solid_ref;
    {
        auto rows = read_csv(data_dir + "/unequal-two-face-solid.csv");
        for (std::size_t i = 1; i < rows.size(); ++i) {
            if (rows[i].size() < 3) continue;
            solid_ref[{to_double(rows[i][0]), to_double(rows[i][1])}] = to_double(rows[i][2]);
        }
    }
    double alpha = k / (rho * cp);
    double e_prev = 0;
    int cells_seq[3] = {192, 384, 768};
    double errs[3];
    double ref_err3600 = 0;
    for (int g = 0; g < 3; ++g) {
        double ref_err = 0;
        errs[g] = run_solid_case(cells_seq[g], 0.5, 3600.0, alpha, &solid_ref, &ref_err);
        if (cells_seq[g] == 384) ref_err3600 = ref_err;
        if (g > 0) {
            double order = std::log(e_prev / errs[g]) / std::log(2.0);
            bool ok = order >= 1.9;
            std::printf("[solid] N=%d L∞误差=%.3e K; 收敛阶=%.2f (须≥1.9) %s\n", cells_seq[g],
                        errs[g], order, ok ? "PASS" : "FAIL");
            if (!ok) ++failures;
        } else {
            std::printf("[solid] N=%d L∞误差=%.3e K\n", cells_seq[g], errs[g]);
        }
        e_prev = errs[g];
    }
    std::printf("[solid] 与测线 t=3600 最大偏差 = %.3e K\n", ref_err3600);

    std::printf("== 站内材料（过渡温区）焓账 ==\n");
    {
        // 站内材料板在类 S0 关柜工况下回冻 3600 s，核对焓账与相变区推进
        Material mat;
        mat.rho = 879;
        mat.k_solid = 0.245;
        mat.k_liquid = 0.166;
        mat.curve = curve_from_station_table({{-20, -40000}, {-10, -20000}, {-1, -2000}, {-0.3, 0},
                                              {0.3, 187000}, {1, 189000}, {10, 209000}});
        PlateSim sim(mat, 0.06, 384);
        sim.set_temperature_profile(std::vector<double>(384, -5.0));
        double e0 = sim.enthalpy_total();
        double t = 0;
        while (t < 3600 - 1e-12) {
            double step = std::min(2.0, 3600.0 - t);
            sim.step(step, FaceBC::conv(19.0, -16.0), FaceBC::conv(13.0, -16.0));
            t += step;
        }
        double usable = sim.usable_cold(-0.3);
        double bal = std::fabs((sim.enthalpy_total() - e0) -
                               (sim.q_left_cum() + sim.q_right_cum())) /
                     std::max(usable, 1.0);
        bool ok = bal <= 0.01;
        auto sol = sim.solidus_crossings_mm();
        std::printf("[station-mushy] 焓账差/可用蓄冷量 = %.3e (限 0.01) %s; 固相线位置:",
                bal, ok ? "PASS" : "FAIL");
        for (double x : sol) std::printf(" %.2fmm", x);
        std::printf("\n");
        if (!ok) ++failures;
    }

    if (failures == 0) {
        std::printf("ALL CHECKS PASSED\n");
        return 0;
    }
    std::printf("校验失败项数: %d\n", failures);
    return 1;
}
