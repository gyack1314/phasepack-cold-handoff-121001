#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {
struct Series {
    unsigned count = 0;
    double minimum = std::numeric_limits<double>::infinity();
    double maximum = -std::numeric_limits<double>::infinity();
    double peak = -1;
    double peak_time = 0;

    void sample(double time, double value) {
        ++count;
        minimum = std::min(minimum, value);
        maximum = std::max(maximum, value);
        if (std::abs(value) > peak) {
            peak = std::abs(value);
            peak_time = time;
        }
    }
};

double number(const std::string& field) {
    std::size_t size = 0;
    const double value = std::stod(field, &size);
    if (size != field.size() || !std::isfinite(value)) {
        throw std::runtime_error("测线上存在无效数值");
    }
    return value;
}

Series read_series(const char* path, const std::string& sample_id, double location) {
    std::ifstream input(path);
    std::string line;
    if (!std::getline(input, line) || line != "case,time_s,location,value") {
        throw std::runtime_error("无法识别测线表头");
    }

    Series series;
    while (std::getline(input, line)) {
        std::istringstream row(line);
        std::string id, time, position, value;
        if (!std::getline(row, id, ',') || !std::getline(row, time, ',') ||
            !std::getline(row, position, ',') || !std::getline(row, value)) {
            throw std::runtime_error("测线列数有误");
        }
        if (id == sample_id && std::abs(number(position) - location) < 1e-10) {
            series.sample(number(time), number(value));
        }
    }
    if (series.count == 0) {
        throw std::runtime_error("该工况没有所请求的位置");
    }
    return series;
}
}

int main(int argc, char** argv) {
    if (argc != 4) {
        std::cerr << "需要测线文件、工况编号和位置\n";
        return 2;
    }
    try {
        const auto result = read_series(argv[1], argv[2], number(argv[3]));
        std::cout << std::fixed << std::setprecision(6)
                  << "采样数=" << result.count
                  << " 最小值=" << result.minimum
                  << " 最大值=" << result.maximum
                  << " 最大幅度时刻(s)=" << result.peak_time << '\n';
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
