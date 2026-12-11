// 共享小工具：CSV 读取、剖面插值、文件读取。
#pragma once
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

inline std::string read_file(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("无法打开文件: " + path);
    std::ostringstream ss;
    ss << in.rdbuf();
    return ss.str();
}

// 简单 CSV：返回行（每行为字段向量），跳过空行。
inline std::vector<std::vector<std::string>> read_csv(const std::string& path) {
    std::string text = read_file(path);
    std::vector<std::vector<std::string>> rows;
    std::istringstream in(text);
    std::string line;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        std::vector<std::string> fields;
        std::string field;
        std::istringstream row(line);
        while (std::getline(row, field, ',')) fields.push_back(field);
        rows.push_back(std::move(fields));
    }
    return rows;
}

inline double to_double(const std::string& s) {
    std::size_t n = 0;
    double v = std::stod(s, &n);
    if (n != s.size()) throw std::runtime_error("数值字段非法: " + s);
    return v;
}

// 分段线性插值：给定 (x[], y[])（x 递增），求 xq 处值；界外取端值。
inline double interp_linear(const std::vector<double>& x, const std::vector<double>& y, double xq) {
    if (x.empty()) throw std::runtime_error("插值表为空");
    if (xq <= x.front()) return y.front();
    if (xq >= x.back()) return y.back();
    for (std::size_t i = 1; i < x.size(); ++i) {
        if (xq < x[i]) {
            double f = (xq - x[i - 1]) / (x[i] - x[i - 1]);
            return y[i - 1] + f * (y[i] - y[i - 1]);
        }
    }
    return y.back();
}

// 把 (x_mm, t_c) 剖面映射到 n 个格心（厚度 L_mm）
inline std::vector<double> profile_to_cells(const std::vector<double>& x_mm,
                                            const std::vector<double>& t_c, double L_mm, int n) {
    std::vector<double> out(n);
    double dx = L_mm / n;
    for (int i = 0; i < n; ++i) out[i] = interp_linear(x_mm, t_c, (i + 0.5) * dx);
    return out;
}
