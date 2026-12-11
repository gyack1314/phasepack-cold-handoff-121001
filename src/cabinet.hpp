// 充冷柜温区模型：柜门开关时段、开/关柜空气温度、两面分别配置的膜系数。
#pragma once
#include <string>
#include <utility>
#include <vector>

struct CabinetZone {
    std::string name;
    std::vector<std::pair<double, double>> open_windows;  // [起, 止) 秒
    double closed_air_c = 0;
    double open_air_c = 0;
    double film_left = 0;   // W/(m^2·K)，第一物理面
    double film_right = 0;  // W/(m^2·K)，第二物理面

    double air_c(double t) const {
        for (const auto& w : open_windows)
            if (t >= w.first && t < w.second) return open_air_c;
        return closed_air_c;
    }
};
