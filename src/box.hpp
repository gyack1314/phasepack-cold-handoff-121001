// 货箱集总模型：箱内空气+包体为单一热容，箱壁等效漏热，
// 各蓄冷板两面与箱内空气耦合（同箱各板面共同影响箱温）。
// 途中开箱核查等作为独立附加热负荷按时段计入。
#pragma once
#include <algorithm>
#include <memory>
#include <optional>
#include <vector>

#include "plate.hpp"

// 分段线性、末点之后保持末值的温度历程（如 station.external_temp_c）
struct PiecewiseLinearSchedule {
    std::vector<std::pair<double, double>> points;  // (t_s, °C)，按 t 递增
    double at(double t) const {
        if (points.empty()) return 0;
        if (t <= points.front().first) return points.front().second;
        for (std::size_t i = 1; i < points.size(); ++i) {
            if (t < points[i].first) {
                double f = (t - points[i - 1].first) / (points[i].first - points[i - 1].first);
                return points[i - 1].second + f * (points[i].second - points[i - 1].second);
            }
        }
        return points.back().second;
    }
};

// 时段性附加热负荷（开箱核查、交通等待等）：ambient 为空表示引用外部温度历程
struct IntervalLoad {
    double t0 = 0, t1 = 0;
    double conductance = 0;                 // W/K
    std::optional<double> ambient_c;        // 固定环境温度
    bool active(double t) const { return t >= t0 && t < t1; }
};

struct BoxParams {
    double heat_capacity = 38500;  // J/K，箱内负荷集总热容
    double wall_conductance = 2.4; // W/K，箱与外界等效漏热
    double film_h = 14;            // W/(m^2·K)，板面-箱内空气膜系数（两面同值）
    double plate_area = 0.38 * 0.26;  // m^2，单面面积
    PiecewiseLinearSchedule external; // 外界温度历程
    std::vector<IntervalLoad> loads;  // 时段附加负荷
};

// 箱+板耦合推进。板用隐式步（箱温滞后一步），箱温对板面热流隐式更新，
// 对该问题的时间常数（数千秒）在 dt≤5s 下稳定且精度充足。
class BoxSim {
  public:
    BoxSim(BoxParams params, double t_b0) : p_(std::move(params)), t_b_(t_b0) {}

    void add_plate(std::shared_ptr<PlateSim> plate) { plates_.push_back(std::move(plate)); }
    std::size_t plate_count() const { return plates_.size(); }
    const std::vector<std::shared_ptr<PlateSim>>& plates() const { return plates_; }
    double box_temp() const { return t_b_; }
    double time() const { return time_; }
    double max_box_temp() const { return t_b_max_; }
    void set_time(double t) { time_ = t; }
    const BoxParams& params() const { return p_; }

    // 深拷贝（用于延期评估的反事实分支）：板状态一并复制
    BoxSim clone() const {
        BoxSim b(p_, t_b_);
        for (auto& pl : plates_) b.add_plate(std::make_shared<PlateSim>(*pl));
        b.time_ = time_;
        b.t_b_max_ = t_b_max_;
        return b;
    }

    // 移除某块板（交接点实物拆除），返回其共享指针
    std::shared_ptr<PlateSim> remove_plate(std::size_t index) {
        auto p = plates_.at(index);
        plates_.erase(plates_.begin() + static_cast<long>(index));
        return p;
    }

    double step(double dt) {
        // 1) 各板以当前箱温为边界推进
        for (auto& pl : plates_) {
            pl->step(dt, FaceBC::conv(p_.film_h, t_b_), FaceBC::conv(p_.film_h, t_b_));
        }
        // 2) 箱温隐式更新：C dT/dt = G(T_ext-T) + Σ hA(T_surf-T) + 附加负荷
        double t_ext = p_.external.at(time_ + dt);
        double g_sum = p_.wall_conductance;
        double rhs = p_.heat_capacity * t_b_ / dt + p_.wall_conductance * t_ext;
        for (auto& pl : plates_) {
            double ha = p_.film_h * p_.plate_area;
            g_sum += 2.0 * ha;
            rhs += ha * (pl->surface_T_left() + pl->surface_T_right());
        }
        for (const auto& ld : p_.loads) {
            if (ld.active(time_ + dt)) {
                double amb = ld.ambient_c.has_value() ? *ld.ambient_c : t_ext;
                g_sum += ld.conductance;
                rhs += ld.conductance * amb;
            }
        }
        t_b_ = rhs / (p_.heat_capacity / dt + g_sum);
        time_ += dt;
        t_b_max_ = std::max(t_b_max_, t_b_);
        return dt;
    }

  private:
    BoxParams p_;
    std::vector<std::shared_ptr<PlateSim>> plates_;
    double t_b_ = 0;
    double time_ = 0;
    double t_b_max_ = -1e30;
};
