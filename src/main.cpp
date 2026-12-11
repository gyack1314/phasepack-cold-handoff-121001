// 冷站蓄冷板交接工具。
// 子命令：
//   verify   独立台架校验（相变面、焓账、单相收敛阶）
//   run      执行交班案例：由充冷柜温度与板履历推算可交货保冷时长，
//            处理延期/换板/归还/转运，输出报告与可回查档案
//   query    按板号与采样时刻回查温度剖面与相变区位置
//   voucher  按凭号（载荷号）查看适用窗口、计划变更、生效配板与短缺范围
#include <cstdio>
#include <cstring>
#include <string>

#include "verify.hpp"

int run_scenario(const std::string& data_dir, const std::string& work_dir,
                 const std::string& carrier_scan_path, const std::string& out_dir);
int run_query(const std::string& data_dir, const std::string& archive_path,
              const std::string& plate, double at_s);
int run_voucher(const std::string& report_path, const std::string& job);

int main(int argc, char** argv) {
    if (argc < 2) {
        std::fprintf(stderr,
                     "用法:\n"
                     "  coldhandoff verify --data <数据目录>\n"
                     "  coldhandoff run --data <数据目录> --work <工作目录> "
                     "--carrier-scan <carrier_scan路径> --out <输出目录>\n"
                     "  coldhandoff query --data <数据目录> --archive <archive.json> "
                     "--plate <板号> --at <秒>\n"
                     "  coldhandoff voucher --report <report.json> --job <载荷号>\n");
        return 2;
    }
    std::string cmd = argv[1];
    std::string data = "data", work = "work", carrier = "carrier_scan", out = "out";
    std::string plate, job, archive, report;
    double at_s = -1;
    for (int i = 2; i < argc; ++i) {
        std::string a = argv[i];
        auto next = [&](const char* name) -> std::string {
            if (i + 1 >= argc) {
                std::fprintf(stderr, "参数 %s 缺少值\n", name);
                std::exit(2);
            }
            return argv[++i];
        };
        if (a == "--data") data = next("--data");
        else if (a == "--work") work = next("--work");
        else if (a == "--carrier-scan") carrier = next("--carrier-scan");
        else if (a == "--out") out = next("--out");
        else if (a == "--plate") plate = next("--plate");
        else if (a == "--job") job = next("--job");
        else if (a == "--archive") archive = next("--archive");
        else if (a == "--report") report = next("--report");
        else if (a == "--at") at_s = std::stod(next("--at"));
        else {
            std::fprintf(stderr, "未知参数: %s\n", a.c_str());
            return 2;
        }
    }
    try {
        if (cmd == "verify") return run_verify(data);
        if (cmd == "run") return run_scenario(data, work, carrier, out);
        if (cmd == "query") {
            if (archive.empty()) archive = out + "/archive.json";
            if (plate.empty() || at_s < 0) {
                std::fprintf(stderr, "query 需要 --plate 与 --at\n");
                return 2;
            }
            return run_query(data, archive, plate, at_s);
        }
        if (cmd == "voucher") {
            if (report.empty()) report = out + "/report.json";
            if (job.empty()) {
                std::fprintf(stderr, "voucher 需要 --job\n");
                return 2;
            }
            return run_voucher(report, job);
        }
        std::fprintf(stderr, "未知子命令: %s\n", cmd.c_str());
        return 2;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "错误: %s\n", e.what());
        return 1;
    }
}
