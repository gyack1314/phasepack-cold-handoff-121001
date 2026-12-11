// 独立台架校验：
//  1) 理想相变样片（chill-hard / chill-soft）：与 Neumann 精确解及 reference.csv
//     对比，相变面位置误差限 0.8 mm；
//  2) 双面不等温固态参考（unequal-two-face-solid）：与解析解对比，
//     并做三套网格的空间加密收敛阶检查（须至少二阶）；
//  3) 焓账核对：板内总焓变化与边界累计热流之差，限可用蓄冷量的 1%。
#pragma once
#include <string>

// 运行全部校验，打印各项测量值与 PASS/FAIL；全部通过返回 0，否则 1。
int run_verify(const std::string& data_dir);
