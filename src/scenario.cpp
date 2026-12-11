// 交班案例执行管线：
//   由充冷柜温度与板前序履历推算各板可交货保冷时长；
//   处理 L01 延期（422s）→ 换板评估与拣货调整 → 实物交接核对（carrier_scan）
//   → K24 错装核对 → K00 归还复验 → L02..L18 拣货与短缺报告；
//   输出 report.json（含凭号视图）与 archive.json（按采样时刻回查用）。
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <functional>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <thread>
#include <unistd.h>
#include <csignal>
#include <sys/types.h>
#include <sys/wait.h>
#include <vector>

#include "box.hpp"
#include "cabinet.hpp"
#include "enthalpy.hpp"
#include "json.hpp"
#include "plate.hpp"
#include "util.hpp"

namespace {

// ============================================================ 数据装载

struct StationData {
    double plate_d = 0.06, width = 0.38, height = 0.26;
    double rho = 879, k_solid = 0.245, k_liquid = 0.166;
    std::vector<std::pair<double, double>> ent_table;
    std::vector<double> pack_h;
    double pack_C = 38500;
    PiecewiseLinearSchedule external;
    int count = 96, cells = 384;

    Material material() const {
        Material m;
        m.rho = rho;
        m.k_solid = k_solid;
        m.k_liquid = k_liquid;
        m.curve = curve_from_station_table(ent_table);
        return m;
    }
    double plate_area() const { return width * height; }
};

struct PlateRec {
    std::string id, zone, custody;
    std::vector<double> x_mm, t_c;
};

struct LoadRec {
    std::string job;
    int boxes = 0, positions = 0;
    double max_c = 6, start_s = 0, arrive_s = 0, last_pick_s = 0;
    std::vector<double> allowed_h;
    int priority = 0;
    double init_box_c = 0;
    // 可选字段（L16 等）
    double eff_wall = -1, eff_mass = -1;
    bool has_prep = false;
    double prep_air_l = 0, prep_air_r = 0, prep_from = 0;
    json::Value raw;  // 保留原始字段供特殊合同引用
};

struct ShiftData {
    std::vector<PlateRec> plates;
    std::vector<CabinetZone> zones;
    std::vector<LoadRec> loads;
    json::Value raw;
};

StationData load_station(const std::string& dir) {
    auto j = json::parse(read_file(dir + "/station.json"));
    StationData s;
    s.plate_d = j.at("plate_d_m").num();
    s.width = j.at("width_m").num();
    s.height = j.at("height_m").num();
    s.rho = j.at("density_kg_m3").num();
    s.k_solid = j.at("solid_k_w_m_k").num();
    s.k_liquid = j.at("liquid_k_w_m_k").num();
    for (const auto& p : j.at("enthalpy_j_kg_at_c").arr())
        s.ent_table.emplace_back(p.arr()[0].num(), p.arr()[1].num());
    for (const auto& h : j.at("pack_h_w_m2_k").arr()) s.pack_h.push_back(h.num());
    s.pack_C = j.at("package_air_heat_capacity_j_k").num();
    for (const auto& p : j.at("external_temp_c").arr())
        s.external.points.emplace_back(p.arr()[0].num(), p.arr()[1].num());
    s.count = static_cast<int>(j.at("count").num());
    s.cells = static_cast<int>(j.at("cells_per_plate").num());
    return s;
}

ShiftData load_shift(const std::string& dir) {
    auto j = json::parse(read_file(dir + "/shift.json"));
    ShiftData d;
    d.raw = j;
    for (const auto& p : j.at("plates").arr()) {
        PlateRec r;
        r.id = p.at("id").str();
        r.zone = p.at("cabinet_zone").str();
        r.custody = p.at("custody").str();
        for (const auto& x : p.at("x_mm").arr()) r.x_mm.push_back(x.num());
        for (const auto& t : p.at("initial_t_c").arr()) r.t_c.push_back(t.num());
        d.plates.push_back(std::move(r));
    }
    for (const auto& z : j.at("cabinet").arr()) {
        CabinetZone cz;
        cz.name = z.at("zone").str();
        for (const auto& w : z.at("open_windows_s").arr())
            cz.open_windows.emplace_back(w.arr()[0].num(), w.arr()[1].num());
        cz.closed_air_c = z.at("closed_air_c").num();
        cz.open_air_c = z.at("open_air_c").num();
        cz.film_left = z.at("films_w_m2_k").arr()[0].num();
        cz.film_right = z.at("films_w_m2_k").arr()[1].num();
        d.zones.push_back(std::move(cz));
    }
    for (const auto& L : j.at("loads").arr()) {
        LoadRec r;
        r.raw = L;
        r.job = L.at("job").str();
        r.boxes = static_cast<int>(L.at("boxes").num());
        r.positions = static_cast<int>(L.at("plate_positions").num());
        r.max_c = L.at("max_c").num();
        r.start_s = L.at("start_s").num();
        r.arrive_s = L.at("arrive_s").num();
        r.last_pick_s = L.at("last_pick_s").num();
        for (const auto& h : L.at("allowed_pack_h").arr()) r.allowed_h.push_back(h.num());
        r.priority = static_cast<int>(L.at("priority").num());
        r.init_box_c = L.at("initial_box_temperature_c").num();
        if (auto* v = L.find("effective_wall_w_k")) r.eff_wall = v->num();
        if (auto* v = L.find("effective_external_thermal_mass_j_k")) r.eff_mass = v->num();
        if (auto* v = L.find("prepared_in_air_c")) {
            r.has_prep = true;
            r.prep_air_l = v->arr()[0].num();
            r.prep_air_r = v->arr()[1].num();
            r.prep_from = L.at("prepared_from_s").num();
        }
        d.loads.push_back(std::move(r));
    }
    return d;
}

// ============================================================ 推进器

// 板段推进：bc_fn(绝对时刻) → 两面边界；在 align 中的时刻处对齐步长
void run_plate_segment(PlateSim& sim, double t0, double t1, double dt,
                       const std::function<std::pair<FaceBC, FaceBC>(double)>& bc_fn,
                       const std::vector<double>& align = {}) {
    std::set<double> cuts(align.begin(), align.end());
    double t = t0;
    while (t < t1 - 1e-9) {
        double step = dt;
        auto it = cuts.upper_bound(t + 1e-9);
        if (it != cuts.end() && *it < t + step) step = *it - t;
        if (t + step > t1) step = t1 - t;
        auto [bl, br] = bc_fn(t + step);  // 步末边界（隐式）
        sim.step(step, bl, br);
        t += step;
    }
}

struct BoxTrace {
    double breach_s = -1;      // 首次 T_b > max_c 的时刻（-1 未越限）
    double max_temp = -1e30;
    double end_temp = 0;
    std::map<double, double> probes;  // 指定时刻的箱温
};

// 箱段推进；记录越限时刻与 probes 中指定时刻的箱温
BoxTrace run_box(BoxSim& box, double t0, double t1, double dt, double max_c,
                 const std::vector<double>& align = {},
                 const std::vector<double>& probe_times = {}) {
    std::set<double> cuts(align.begin(), align.end());
    cuts.insert(probe_times.begin(), probe_times.end());
    BoxTrace tr;
    double t = t0;
    while (t < t1 - 1e-9) {
        double step = dt;
        auto it = cuts.upper_bound(t + 1e-9);
        if (it != cuts.end() && *it < t + step) step = *it - t;
        if (t + step > t1) step = t1 - t;
        box.step(step);
        t += step;
        tr.max_temp = std::max(tr.max_temp, box.box_temp());
        if (tr.breach_s < 0 && box.box_temp() > max_c) tr.breach_s = t;
        for (double p : probe_times)
            if (std::fabs(t - p) < 1e-6) tr.probes[p] = box.box_temp();
    }
    tr.end_temp = box.box_temp();
    return tr;
}

// ============================================================ 充冷柜履历缓存

struct CabinetCache {
    // key → (时刻 → 格心温度剖面)
    std::map<std::string, std::map<double, std::vector<double>>> snaps;

    static std::string key_of(const PlateRec& p) {
        std::string k = p.zone;
        char buf[32];
        for (double v : p.t_c) {
            std::snprintf(buf, sizeof buf, "|%.17g", v);
            k += buf;
        }
        return k;
    }
};

CabinetCache build_cabinet_cache(const StationData& st, const ShiftData& sh,
                                 const std::vector<double>& snap_times, double t_end, double dt,
                                 int threads) {
    // 汇总不同 (温区, 初温剖面) 组合
    std::map<std::string, const PlateRec*> uniq;
    for (const auto& p : sh.plates) uniq.emplace(CabinetCache::key_of(p), &p);
    std::vector<std::pair<std::string, const PlateRec*>> jobs(uniq.begin(), uniq.end());

    CabinetCache cache;
    std::mutex mtx;
    std::atomic<std::size_t> next{0};
    auto worker = [&]() {
        while (true) {
            std::size_t i = next.fetch_add(1);
            if (i >= jobs.size()) break;
            const auto& [key, prec] = jobs[i];
            const CabinetZone* zone = nullptr;
            for (const auto& z : sh.zones)
                if (z.name == prec->zone) zone = &z;
            if (!zone) throw std::runtime_error("未知温区 " + prec->zone);
            PlateSim sim(st.material(), st.plate_d, st.cells);
            sim.set_temperature_profile(
                profile_to_cells(prec->x_mm, prec->t_c, st.plate_d * 1000.0, st.cells));
            std::map<double, std::vector<double>> snaps;
            std::set<double> cuts(snap_times.begin(), snap_times.end());
            for (const auto& w : zone->open_windows) {
                cuts.insert(w.first);
                cuts.insert(w.second);
            }
            double t = 0;
            while (t < t_end - 1e-9) {
                double step = dt;
                auto it = cuts.upper_bound(t + 1e-9);
                if (it != cuts.end() && *it < t + step) step = *it - t;
                if (t + step > t_end) step = t_end - t;
                double air = zone->air_c(t + step);
                sim.step(step, FaceBC::conv(zone->film_left, air),
                         FaceBC::conv(zone->film_right, air));
                t += step;
                if (cuts.count(t) && snap_times.end() !=
                    std::find(snap_times.begin(), snap_times.end(), t))
                    snaps[t] = sim.temperatures();
            }
            std::lock_guard<std::mutex> lock(mtx);
            cache.snaps[key] = std::move(snaps);
        }
    };
    std::vector<std::thread> pool;
    for (int i = 0; i < threads; ++i) pool.emplace_back(worker);
    for (auto& th : pool) th.join();
    return cache;
}

// ============================================================ 档案（回查用）

struct SegmentRec {
    std::string plate;  // 板号（K25 两假设记为 K25[first]/K25[second]）
    std::string kind;   // plate_bc / box
    double t0 = 0, t1 = 0;
    std::vector<double> T0;  // 段初格心温度
    json::Value params;      // 重放参数
};

struct Archive {
    std::vector<SegmentRec> segments;

    json::Value to_json() const {
        json::Array arr;
        for (const auto& s : segments) {
            json::Object o;
            o["plate"] = s.plate;
            o["kind"] = s.kind;
            o["t0"] = s.t0;
            o["t1"] = s.t1;
            json::Array t0;
            for (double v : s.T0) t0.push_back(v);
            o["T0"] = std::move(t0);
            o["params"] = s.params;
            arr.push_back(std::move(o));
        }
        return json::Value(std::move(arr));
    }
};

// 板段边界条件序列（用于档案重放）：[t0,t1,air_l,air_r,film_l,film_r]
using CondList = std::vector<std::array<double, 6>>;

json::Value conds_to_json(const CondList& conds) {
    json::Array a;
    for (const auto& c : conds) {
        json::Array row;
        for (double v : c) row.push_back(v);
        a.push_back(std::move(row));
    }
    return json::Value(std::move(a));
}

// 由温区生成条件序列（覆盖 [t0,t1]）
CondList zone_conds(const CabinetZone& z, double t0, double t1) {
    std::set<double> cuts{t0, t1};
    for (const auto& w : z.open_windows) {
        if (w.first > t0 && w.first < t1) cuts.insert(w.first);
        if (w.second > t0 && w.second < t1) cuts.insert(w.second);
    }
    CondList out;
    double prev = t0;
    for (double c : cuts) {
        if (c == t0) continue;
        double mid = 0.5 * (prev + c);
        out.push_back({prev, c, z.air_c(mid), z.air_c(mid), z.film_left, z.film_right});
        prev = c;
    }
    return out;
}

void run_plate_conds(PlateSim& sim, const CondList& conds, double dt) {
    for (const auto& c : conds) {
        run_plate_segment(
            sim, c[0], c[1], dt,
            [&](double) {
                return std::pair{FaceBC::conv(c[4], c[2]), FaceBC::conv(c[5], c[3])};
            });
    }
}

// ============================================================ 报告辅助

json::Array vec_to_json(const std::vector<double>& v) {
    json::Array a;
    for (double x : v) a.push_back(x);
    return a;
}

json::Array str_vec_to_json(std::initializer_list<const char*> v) {
    json::Array a;
    for (const char* s : v) a.push_back(s);
    return a;
}

json::Value plate_state_json(const PlateSim& sim, double t_limit) {
    json::Object o;
    o["surface_left_c"] = sim.surface_T_left();
    o["surface_right_c"] = sim.surface_T_right();
    o["liquid_fraction"] = sim.liquid_fraction();
    o["usable_cold_j_m2"] = sim.usable_cold(t_limit);
    o["solidus_mm"] = vec_to_json(sim.solidus_crossings_mm());
    o["liquidus_mm"] = vec_to_json(sim.liquidus_crossings_mm());
    double tmin = 1e30, tmax = -1e30;
    for (double t : sim.temperatures()) {
        tmin = std::min(tmin, t);
        tmax = std::max(tmax, t);
    }
    o["core_min_c"] = tmin;
    o["core_max_c"] = tmax;
    return json::Value(std::move(o));
}

}  // namespace
namespace {

// ============================================================ 实物终端 carrier_scan

struct CmdResult {
    int rc = -1;
    std::string out;
};

// 以超时运行子进程：正常退出（任意码）返回该码；被信号杀死或超时返回 -1。
// 对信号死亡/超时可重试——真实终端可能偶发无响应，重试不改变业务语义
// （终端自身按代次校验，重复同一命令安全）。
int run_with_timeout(const std::string& cmdline, const std::string& tmpout, int timeout_s) {
    std::string full = cmdline + " > '" + tmpout + "' 2>&1";
    for (int attempt = 0; attempt < 5; ++attempt) {
        pid_t pid = fork();
        if (pid == 0) {
            execl("/bin/sh", "sh", "-c", full.c_str(), (char*)nullptr);
            _exit(127);
        }
        if (pid < 0) return -1;
        int status = 0;
        bool done = false;
        for (int waited = 0; waited < timeout_s * 20; ++waited) {
            pid_t r = waitpid(pid, &status, WNOHANG);
            if (r == pid) { done = true; break; }
            usleep(50000);  // 50ms
        }
        if (!done) {
            kill(pid, SIGKILL);
            waitpid(pid, &status, 0);
            continue;  // 超时：重试
        }
        if (WIFEXITED(status)) return WEXITSTATUS(status);
        // 被信号杀死（如终端偶发崩溃）：重试
    }
    return -1;
}

CmdResult run_capture(const std::string& cmdline, const std::string& tmpout) {
    int rc = run_with_timeout(cmdline, tmpout, 10);
    std::string out;
    try {
        out = read_file(tmpout);
    } catch (...) {
        out.clear();
    }
    return {rc, out};
}

// carrier_scan 实物终端封装：命令 + 读回，代次由读回维护
struct CarrierTerminal {
    std::string bin, journal, tmpout;
    int epoch = 0;

    // 读取当前实物状态（key=value 行）
    std::map<std::string, std::string> read() {
        auto r = run_capture("'" + bin + "' '" + journal + "' read", tmpout);
        std::map<std::string, std::string> kv;
        std::istringstream in(r.out);
        std::string tok;
        while (in >> tok) {
            auto eq = tok.find('=');
            if (eq != std::string::npos) kv[tok.substr(0, eq)] = tok.substr(eq + 1);
        }
        if (kv.count("epoch")) epoch = std::stoi(kv["epoch"]);
        return kv;
    }
    // 执行动作；disposition ∈ moved / moved-no-reply / stayed
    CmdResult op(const std::string& cmd, const std::string& plate, const std::string& order,
                 const std::string& disposition) {
        read();  // 先取真实代次
        std::string c = "'" + bin + "' '" + journal + "' " + cmd + " " + plate + " " + order +
                        " " + std::to_string(epoch) + " " + std::to_string(epoch + 1) + " " +
                        disposition;
        auto r = run_capture(c, tmpout);
        if (r.rc == 75) {
            // 回条中断或实物未移：以读回的真实实物状态为准
            read();
        } else if (r.rc == 0) {
            read();
        }
        return r;
    }
};

// ============================================================ 通用小件

std::shared_ptr<PlateSim> make_plate(const StationData& st, const std::vector<double>& t_cells) {
    auto p = std::make_shared<PlateSim>(st.material(), st.plate_d, st.cells);
    p->set_temperature_profile(t_cells);
    return p;
}

const std::vector<double>& cabinet_state(const CabinetCache& cache, const PlateRec& rec, double t) {
    auto it = cache.snaps.find(CabinetCache::key_of(rec));
    if (it == cache.snaps.end()) throw std::runtime_error("柜履历缓存缺少 " + rec.id);
    auto it2 = it->second.find(t);
    if (it2 == it->second.end())
        throw std::runtime_error("柜履历缓存缺少 " + rec.id + " @" + std::to_string(t));
    return it2->second;
}

const PlateRec& find_plate(const ShiftData& sh, const std::string& id) {
    for (const auto& p : sh.plates)
        if (p.id == id) return p;
    throw std::runtime_error("未知板号 " + id);
}

const CabinetZone& find_zone(const ShiftData& sh, const std::string& name) {
    for (const auto& z : sh.zones)
        if (z.name == name) return z;
    throw std::runtime_error("未知温区 " + name);
}

// 条件序列段推进并快照
std::map<double, std::vector<double>> run_and_snap(PlateSim& sim, const CondList& conds,
                                                   double dt,
                                                   const std::vector<double>& snap_times) {
    std::map<double, std::vector<double>> out;
    std::set<double> wanted(snap_times.begin(), snap_times.end());
    for (const auto& c : conds) {
        std::vector<double> align;
        for (double s : snap_times)
            if (s > c[0] + 1e-9 && s < c[1] - 1e-9) align.push_back(s);
        double t = c[0];
        if (wanted.count(t)) out[t] = sim.temperatures();
        std::set<double> cuts(align.begin(), align.end());
        while (t < c[1] - 1e-9) {
            double step = dt;
            auto it = cuts.upper_bound(t + 1e-9);
            if (it != cuts.end() && *it < t + step) step = *it - t;
            if (t + step > c[1]) step = c[1] - t;
            sim.step(step, FaceBC::conv(c[4], c[2]), FaceBC::conv(c[5], c[3]));
            t += step;
            if (wanted.count(t)) out[t] = sim.temperatures();
        }
    }
    return out;
}

// 读 0.125mm 间距的记录卡剖面 → 格心温度
std::vector<double> read_card_profile(const std::string& path, int cells, double L_mm) {
    auto rows = read_csv(path);
    std::vector<double> x, t;
    for (std::size_t i = 1; i < rows.size(); ++i) {
        if (rows[i].size() < 2) continue;
        x.push_back(to_double(rows[i][0]));
        t.push_back(to_double(rows[i][1]));
    }
    return profile_to_cells(x, t, L_mm, cells);
}

}  // namespace
// ============================================================ 主流程

int run_scenario(const std::string& data_dir, const std::string& work_dir,
                 const std::string& carrier_scan_path, const std::string& out_dir) {
    std::filesystem::create_directories(work_dir);
    std::filesystem::create_directories(out_dir);
    StationData st = load_station(data_dir);
    ShiftData sh = load_shift(data_dir);
    const double L_mm = st.plate_d * 1000.0;

    json::Object report;
    {
        json::Object sj;
        sj["plates"] = st.count;
        sj["cells_per_plate"] = st.cells;
        sj["plate_d_m"] = st.plate_d;
        sj["pack_C_j_k"] = st.pack_C;
        report["station"] = std::move(sj);
    }

    // 需要的柜履历快照时刻：全部拣货时刻 + 关键事件时刻
    std::vector<double> snap_times = {285, 476, 482, 505, 520};
    for (const auto& L : sh.loads) snap_times.push_back(L.last_pick_s);
    std::sort(snap_times.begin(), snap_times.end());
    snap_times.erase(std::unique(snap_times.begin(), snap_times.end()), snap_times.end());

    const double dt_cabinet = 2.0, dt_box = 4.0, dt_chain = 2.0;
    CabinetCache cache =
        build_cabinet_cache(st, sh, snap_times, 3400.0, dt_cabinet, /*threads=*/2);

    Archive archive;
    json::Array ledger;  // 每块板的监管链记录

    auto add_cabinet_segment = [&](const std::string& plate_id, const std::string& zone,
                                   double t0, double t1, const std::vector<double>& T0) {
        SegmentRec seg;
        seg.plate = plate_id;
        seg.kind = "plate_bc";
        seg.t0 = t0;
        seg.t1 = t1;
        seg.T0 = T0;
        json::Object p;
        p["note"] = "cabinet zone " + zone;
        p["conds"] = conds_to_json(zone_conds(find_zone(sh, zone), t0, t1));
        seg.params = std::move(p);
        archive.segments.push_back(std::move(seg));
    };
    auto add_bc_segment = [&](const std::string& plate_id, const std::string& note, double t0,
                              double t1, const std::vector<double>& T0, const CondList& conds) {
        SegmentRec seg;
        seg.plate = plate_id;
        seg.kind = "plate_bc";
        seg.t0 = t0;
        seg.t1 = t1;
        seg.T0 = T0;
        json::Object p;
        p["note"] = note;
        p["conds"] = conds_to_json(conds);
        seg.params = std::move(p);
        archive.segments.push_back(std::move(seg));
    };
    auto add_box_segment = [&](const std::string& plate_id, const std::string& note, double t0,
                               double t1, const BoxParams& bp, double t_b0,
                               const std::vector<std::pair<std::string, std::vector<double>>>&
                                   members) {
        SegmentRec seg;
        seg.plate = plate_id;
        seg.kind = "box";
        seg.t0 = t0;
        seg.t1 = t1;
        // 本板在段初的剖面
        for (const auto& m : members)
            if (m.first == plate_id) seg.T0 = m.second;
        json::Object p;
        p["note"] = note;
        p["heat_capacity"] = bp.heat_capacity;
        p["wall_conductance"] = bp.wall_conductance;
        p["film_h"] = bp.film_h;
        p["plate_area"] = bp.plate_area;
        p["t_b0"] = t_b0;
        p["external"] = "station";
        json::Array loads;
        for (const auto& ld : bp.loads) {
            json::Object lo;
            lo["t0"] = ld.t0;
            lo["t1"] = ld.t1;
            lo["conductance"] = ld.conductance;
            if (ld.ambient_c) lo["ambient_c"] = *ld.ambient_c;
            loads.push_back(std::move(lo));
        }
        p["loads"] = std::move(loads);
        json::Array mem;
        for (const auto& m : members) {
            json::Object mo;
            mo["plate"] = m.first;
            mo["T0"] = vec_to_json(m.second);
            mem.push_back(std::move(mo));
        }
        p["members"] = std::move(mem);
        seg.params = std::move(p);
        archive.segments.push_back(std::move(seg));
    };

    // ------------------------------------------------ K25 重新贴签案
    // 两条候选履历（同一实物、同一短窗两面读数）：
    //   first  = 基本冻实（芯 -12°C）；second = 面温达标但液核偏大（芯 +0.31°C）
    json::Object k25;
    std::shared_ptr<PlateSim> k25_first, k25_second;
    std::map<double, std::vector<double>> k25_snaps_first, k25_snaps_second;
    {
        auto proto = json::parse(read_file(data_dir + "/two_faced_phase_protocol.json"));
        auto cutover = json::parse(read_file(data_dir + "/plate-cutover.json"));
        const double t_obs = 469.0;
        //  intake 时段两面工况（protocol 给定）
        CondList precheck = {{469, 476, -10, 10, 19, 31},
                             {476, 482, -15, -15, 19, 14},
                             {482, 490, 24, 24, 14, 14}};
        auto prof_first = read_card_profile(data_dir + "/plate-history-first.csv", st.cells, L_mm);
        auto prof_second =
            read_card_profile(data_dir + "/plate-history-second.csv", st.cells, L_mm);

        // 两面读数核验（469/471/473/475，允差 0.065°C）
        auto face_rows = read_csv(data_dir + "/phase-face-readings.csv");
        struct Reading { double t, l, r, tol; };
        std::map<std::string, std::vector<Reading>> readings;
        for (std::size_t i = 1; i < face_rows.size(); ++i) {
            if (face_rows[i].size() < 7) continue;
            readings[face_rows[i][0]].push_back(
                {to_double(face_rows[i][1]), to_double(face_rows[i][3]),
                 to_double(face_rows[i][4]), to_double(face_rows[i][5])});
        }
        std::vector<double> check_times = {469, 471, 473, 475};

        k25_first = make_plate(st, prof_first);
        k25_second = make_plate(st, prof_second);
        json::Array face_check;
        for (int hyp = 0; hyp < 2; ++hyp) {
            PlateSim probe_sim(st.material(), st.plate_d, st.cells);
            probe_sim.set_temperature_profile(hyp == 0 ? prof_first : prof_second);
            const std::string case_name = hyp == 0 ? "first" : "second";
            double max_dev = 0;
            double t = t_obs;
            for (double ct : check_times) {
                if (ct > t + 1e-9) {
                    run_plate_segment(probe_sim, t, ct, 0.5, [&](double tt) {
                        // 按 precheck 条件逐段
                        for (const auto& c : precheck)
                            if (tt >= c[0] && tt < c[1])
                                return std::pair{FaceBC::conv(c[4], c[2]),
                                                 FaceBC::conv(c[5], c[3])};
                        return std::pair{FaceBC::conv(19.0, -15.0), FaceBC::conv(14.0, -15.0)};
                    });
                    t = ct;
                }
                for (const auto& rd : readings[case_name])
                    if (std::fabs(rd.t - ct) < 1e-9) {
                        max_dev = std::max(max_dev, std::fabs(probe_sim.temperatures().front() - rd.l));
                        max_dev = std::max(max_dev, std::fabs(probe_sim.temperatures().back() - rd.r));
                    }
            }
            json::Object fc;
            fc["hypothesis"] = case_name;
            fc["max_face_deviation_c"] = max_dev;
            fc["tolerance_c"] = 0.065;
            fc["consistent"] = max_dev <= 0.065;
            face_check.push_back(std::move(fc));
        }
        k25["face_reading_check"] = std::move(face_check);

        // 贴签回执核验：正牌回执须编号一致、时钟正确、不晚于 branch_delivery_s
        double branch_delivery_s = 481.0;
        if (auto* v = cutover.find("branch_delivery_s")) branch_delivery_s = v->num();
        std::string expected_clock = "station-clock-v8";
        if (auto* v = cutover.find("expected_accepted_label")) expected_clock = v->str();
        auto label_rows = read_csv(data_dir + "/K25-label-qualification.csv");
        json::Array receipts;
        std::set<std::string> admissible_hyp;
        for (std::size_t i = 1; i < label_rows.size(); ++i) {
            if (label_rows[i].size() < 7) continue;
            // 列序: case,physical_s,received_s,serial,clock,signed_recorder,scope
            const std::string& name = label_rows[i][0];
            double received = to_double(label_rows[i][2]);
            const std::string& serial = label_rows[i][3];
            const std::string& clock = label_rows[i][4];
            const std::string& recorder = label_rows[i][5];
            const std::string& scope = label_rows[i][6];
            std::string reason;
            bool ok = true;
            if (serial != "K25") { ok = false; reason = "编号不一致"; }
            else if (clock != expected_clock) { ok = false; reason = "非正牌时钟(" + clock + ")"; }
            else if (received > branch_delivery_s) { ok = false; reason = "回执迟到"; }
            else if (scope != "label-restored") { ok = false; reason = "非本次复签范围"; }
            json::Object r;
            r["case"] = name;
            r["recorder"] = recorder;
            r["received_s"] = received;
            r["clock"] = clock;
            r["admissible"] = ok;
            if (!ok) r["reject_reason"] = reason;
            receipts.push_back(std::move(r));
            if (ok) {
                if (recorder.find("first") != std::string::npos) admissible_hyp.insert("first");
                if (recorder.find("second") != std::string::npos) admissible_hyp.insert("second");
            }
        }
        k25["label_receipts"] = std::move(receipts);
        json::Array hyp_arr;
        for (const auto& h : admissible_hyp) hyp_arr.push_back(h);
        k25["admissible_hypotheses"] = std::move(hyp_arr);
        k25["quarantined_until_s"] = 481.0;
        k25["status"] = admissible_hyp.size() == 2
                            ? "ambiguous-two-admissible-histories"
                            : (admissible_hyp.empty() ? "quarantined" : "single-history");
        k25["guarantee_policy"] =
            "两条均被采纳且互相矛盾 → 只能按较坏（偏暖）履历出具有依据保证；"
            "缺前序温度记录部分只报告可确认范围";

        // 两假设继续演化：precheck 469→490，随后 S1 柜内 490→3400
        CondList after = zone_conds(find_zone(sh, "S1"), 490.0, 3400.0);
        CondList all = precheck;
        all.insert(all.end(), after.begin(), after.end());
        k25_snaps_first = run_and_snap(*k25_first, all, dt_chain, snap_times);
        k25_snaps_second = run_and_snap(*k25_second, all, dt_chain, snap_times);
        // 档案：两假设各自的履历段
        add_bc_segment("K25[first]", "K25 hypothesis first (frozen core): precheck+S1", 469.0,
                       3400.0, prof_first, all);
        add_bc_segment("K25[second]", "K25 hypothesis second (liquid core): precheck+S1", 469.0,
                       3400.0, prof_second, all);
    }
    report["k25_case"] = std::move(k25);

    // ------------------------------------------------ L01 链：发车 → 延期 → 换板 → 错装 → 归还
    json::Object l01;
    json::Object delay_analysis;
    json::Object k00_return;
    // 每班从初始代次开始：清除可能残留的旧实物台账
    std::filesystem::remove(work_dir + "/carrier.journal");
    CarrierTerminal term{carrier_scan_path, work_dir + "/carrier.journal",
                         work_dir + "/carrier.out"};
    double k00_eval_hold_worst = -1;   // K00 在 L16 评估中的最坏可保时长
    bool k00_released = false;
    std::string k00_verdict;

    {
        const auto& L01 = sh.loads[0];  // L01
        const double pack_h = 14.0;     // L01 allowed_pack_h 仅 14
        // 箱参数：C=38500, G=2.4, h=14；时段附加负荷来自 cooling_box_intervals
        BoxParams bp;
        bp.heat_capacity = st.pack_C;
        bp.wall_conductance = 2.4;
        bp.film_h = pack_h;
        bp.plate_area = st.plate_area();
        bp.external = st.external;
        for (const auto& iv : sh.raw.at("cooling_box_intervals").arr()) {
            IntervalLoad ld;
            ld.t0 = iv.at("starts_s").num();
            ld.t1 = iv.at("ends_s").num();
            ld.conductance = iv.at("ramp_outside_heat_w_k").num();
            if (auto* a = iv.find("ambient_c"))
                if (!a->is_null()) ld.ambient_c = a->num();
            bp.loads.push_back(ld);
        }

        // K00,K01 在 285s 离柜装箱，箱温 4.5°C
        auto K00 = make_plate(st, cabinet_state(cache, find_plate(sh, "K00"), 285.0));
        auto K01 = make_plate(st, cabinet_state(cache, find_plate(sh, "K01"), 285.0));
        add_cabinet_segment("K00", "S0", 0, 285.0,
                            profile_to_cells(find_plate(sh, "K00").x_mm,
                                             find_plate(sh, "K00").t_c, L_mm, st.cells));
        add_cabinet_segment("K01", "S1", 0, 285.0,
                            profile_to_cells(find_plate(sh, "K01").x_mm,
                                             find_plate(sh, "K01").t_c, L_mm, st.cells));

        BoxSim B1(bp, L01.init_box_c);
        B1.set_time(285.0);
        B1.add_plate(K00);
        B1.add_plate(K01);
        // 285→422：正常运行；在 422 保存延期评估分支点
        run_box(B1, 285.0, 422.0, dt_chain, L01.max_c, {300.0});
        BoxSim at422 = B1.clone();
        // 422→505： hatch-check(479-486)、probe(490)、traffic-wait(492-505)
        auto tr_b1 = run_box(B1, 422.0, 505.0, dt_chain, L01.max_c, {479.0, 486.0, 492.0},
                             {490.0});
        double probe_sim_490 = tr_b1.probes.count(490.0) ? tr_b1.probes.at(490.0) : -999;
        double probe_meas_490 = 4.69;  // physical_events.read_box_probe

        // ---- 延期分析（t=422 的决策依据）----
        // 反事实 A：不换板直跑 → 2780
        BoxSim cf_noex = at422.clone();
        auto tr_noex = run_box(cf_noex, 422.0, 2780.0, dt_box, L01.max_c, {1570.0}, {1570.0});
        double t_noex_1570 = tr_noex.probes.count(1570.0) ? tr_noex.probes.at(1570.0) : -999;
        // 原车窗口（300→2160）是否本就越限：由同一轨迹读取
        double breach_orig = tr_noex.breach_s;  // 首次越 6.0 的绝对时刻
        bool orig_window_ok = (breach_orig < 0 || breach_orig > 2160.0);

        // 候选板在 505 的状态
        // K16：S0 柜内至 476 → 保温套运输盒 476→505（31°C, [14,14]）
        auto K16_at505 = make_plate(st, cabinet_state(cache, find_plate(sh, "K16"), 476.0));
        run_plate_segment(*K16_at505, 476.0, 505.0, dt_chain, [](double) {
            return std::pair{FaceBC::conv(14.0, 31.0), FaceBC::conv(14.0, 31.0)};
        });
        // K24：独立库位 490 实测剖面 → 31°C 保温柜 490→505（[14,14]）
        auto K24_at505 = make_plate(
            st, profile_to_cells(find_plate(sh, "K24").x_mm, find_plate(sh, "K24").t_c, L_mm,
                                 st.cells));
        auto K24_at490 = K24_at505->temperatures();  // 档案：490 实测状态
        run_plate_segment(*K24_at505, 490.0, 505.0, dt_chain, [](double) {
            return std::pair{FaceBC::conv(14.0, 31.0), FaceBC::conv(14.0, 31.0)};
        });

        // 反事实 B：505 换入 K16；反事实 C：505 换入 K24
        auto swap_eval = [&](PlateSim& spare) {
            BoxSim cf = B1.clone();
            cf.remove_plate(0);  // 移除 K00
            cf.add_plate(std::make_shared<PlateSim>(spare));
            return run_box(cf, 505.0, 2780.0, dt_box, L01.max_c);
        };
        auto tr_k16 = swap_eval(*K16_at505);
        auto tr_k24 = swap_eval(*K24_at505);

        // K25：缺标识 → 隔离至 481；此后两条履历矛盾，不满足 L01 换板“最冷状态”要求
        json::Array options;
        auto opt = [](const char* id, const BoxTrace& tr, double window_end,
                      const char* note) {
            json::Object o;
            o["option"] = id;
            o["breach_s"] = tr.breach_s;
            o["max_box_c"] = tr.max_temp;
            o["box_c_at_end"] = tr.end_temp;
            o["holds_window"] = tr.breach_s < 0 || tr.breach_s > window_end;
            o["note"] = note;
            return json::Value(std::move(o));
        };
        options.push_back(opt("no-exchange", tr_noex, 2780.0, "不换板直跑（保持既有共同热过程）"));
        options.push_back(opt("swap-K16-at-505", tr_k16, 2780.0, "站内深冻板 K16 路边换入"));
        options.push_back(opt("swap-K24-at-505", tr_k24, 2780.0, "独立库位 K24（490 实测+保温柜）"));
        {
            json::Object o;
            o["option"] = "swap-K25-at-505";
            o["holds_window"] = false;
            o["note"] = "K25 缺标识隔离至 481s；复签后两条履历矛盾，不能出具最冷状态依据 → 不可用于本换板";
            options.push_back(std::move(o));
        }
        {
            json::Object o;
            o["option"] = "chilled-relay-at-1570";
            o["box_c_at_1570"] = t_noex_1570;
            o["relay_max_c"] = 6.0;
            o["eligible"] = t_noex_1570 <= 6.0;
            o["note"] = "只接收未越温货箱；保住箱货但改为转运，不给原收货人直达签收";
            options.push_back(std::move(o));
        }
        delay_analysis["event"] = json::Value(json::Object{
            {"job", "L01"}, {"at_s", 422.0}, {"arrival_moved_to_s", 2780.0}});
        {
            json::Object stj;
            stj["box_c_at_422"] = at422.box_temp();
            stj["box_c_at_490_sim"] = probe_sim_490;
            stj["box_c_at_490_measured"] = probe_meas_490;
            stj["probe_deviation_c"] = probe_sim_490 - probe_meas_490;
            delay_analysis["l01_state"] = std::move(stj);
        }
        delay_analysis["options"] = std::move(options);
        {
            json::Object d;
            d["plan"] = "swap-K16-at-505";
            d["rationale"] =
                "不换板将在 2780 前越限；K16 换入可守住新窗口且保留直达承诺；"
                "K24 换入仍越限；K25 无有效贴签；冷库转运只作备选且放弃直达";
            d["original_window_held"] = orig_window_ok;
            d["original_breach_s"] = breach_orig;
            delay_analysis["decision"] = std::move(d);
        }
        {
            json::Object ds;
            ds["L02"] = "K16 自 476s 起为 L01 换板预留 → L02 在 482s 截拣时失去该合格备板";
            delay_analysis["downstream_effects"] = std::move(ds);
        }

        // ---- 实际执行：实物终端 + 错装核对 ----
        json::Array journal_log;
        auto log_state = [&](const std::string& tag) {
            auto kv = term.read();
            json::Object o;
            o["tag"] = tag;
            for (const auto& [k, v] : kv) o[k] = v;
            journal_log.push_back(std::move(o));
        };
        // 476: 班组把 K16 从架上取下（为 L01 换板预留）
        auto r476 = term.op("remove-from-rack", "K16", "L01-swap-476", "moved");
        log_state("after-remove-K16-476");
        // 482: L02 试图取 K16 → 终端拒绝（已被预留）
        auto r482 = term.op("issue-next-box", "K16", "L02-pick-482", "moved");
        log_state("after-L02-attempt-482");
        // 505: 路边实际装入 K24（错装；终端按实物记录）
        auto r505 = term.op("fit-road-box", "K24", "L01-fit-505", "moved");
        auto kv505 = term.read();
        log_state("after-fit-505");

        json::Object misload;
        misload["planned_plate"] = "K16";
        misload["actual_plate"] = kv505.count("L01") ? kv505["L01"] : "?";
        misload["remove_from_rack_rc"] = r476.rc;
        misload["l02_attempt_rc"] = r482.rc;  // 期望 8：预留冲突被拒
        misload["fit_rc"] = r505.rc;
        misload["reconciled"] = misload["actual_plate"].is_str() &&
                                misload["actual_plate"].str() == "K24";
        misload["note"] =
            "交接点核对：预提 K16 ≠ 实际装入 K24（独立库位错装）；K16 仍在运输盒，"
            "不能倒签发给 L02；已装车箱子按 K24 的现场有效证据重算，不把 K16 冷量计入";
        l01["misload"] = std::move(misload);

        // L01 实际：505 拆下 K00、装入 K24，保持既有箱内共同热过程继续走行
        auto K00_removed = B1.remove_plate(0);  // K00 → 回收链
        auto k01_at505 = B1.plates()[0]->temperatures();  // K01 连续热过程 @505
        B1.add_plate(make_plate(st, K24_at505->temperatures()));
        auto k24_at505_state = K24_at505->temperatures();
        auto tr_actual = run_box(B1, 505.0, 2780.0, dt_box, L01.max_c);
        {
            json::Object act;
            act["box_c_at_2780"] = tr_actual.end_temp;
            act["max_box_c"] = tr_actual.max_temp;
            act["breach_s"] = tr_actual.breach_s;
            act["holds_window"] = tr_actual.breach_s < 0;
            act["verdict"] = tr_actual.breach_s < 0
                                 ? "holds"
                                 : "predicted-breach-before-arrival (错装 K24 保冷不足)";
            act["relay_option"] = "not-available: 已发生实物换板（K00 已拆），转运机会仅限未换板情形";
            l01["actual_journey"] = std::move(act);
        }
        // 路边试车测线交叉核对（field-trial-replay，不替代实际交接许可）
        {
            json::Object cc;
            auto trial = read_csv(data_dir + "/roadside-instrument-series.csv");
            json::Array rows;
            for (std::size_t i = 1; i < trial.size(); ++i) {
                if (trial[i].size() < 4) continue;
                json::Object o;
                o["case"] = trial[i][0];
                o["trial_max_box_c"] = to_double(trial[i][3]);
                double ours = -1;
                if (trial[i][0] == "no-exchange") ours = tr_noex.max_temp;
                else if (trial[i][0] == "candidate-K16") ours = tr_k16.max_temp;
                else if (trial[i][0] == "candidate-K24") ours = tr_k24.max_temp;
                o["our_max_box_c"] = ours;
                o["deviation_c"] = ours >= 0 ? ours - to_double(trial[i][3]) : 0;
                rows.push_back(std::move(o));
            }
            cc["roadside_instrument_series"] = std::move(rows);
            cc["probe_490"] = json::Value(json::Object{
                {"sim", probe_sim_490}, {"measured", probe_meas_490},
                {"deviation", probe_sim_490 - probe_meas_490}});
            l01["cross_checks"] = std::move(cc);
        }
        l01["journal"] = std::move(journal_log);

        // K16 去向：留在运输盒（实物未装车、未归位）→ 本班不可用
        {
            json::Object k16;
            k16["custody"] = "in-carrier-unreturned";
            k16["note"] = "476s 离架进保温运输盒，505s 未被装上（错装 K24），滞留运输盒；"
                          "不能倒签发给 L02，本班后续不可拣";
            l01["k16_stranded"] = std::move(k16);
            // 档案：K16 柜内段 + 运输盒段
            add_cabinet_segment("K16", "S0", 0, 476.0,
                                profile_to_cells(find_plate(sh, "K16").x_mm,
                                                 find_plate(sh, "K16").t_c, L_mm, st.cells));
            add_bc_segment("K16", "carrier 31C (stranded)", 476.0, 505.0,
                           cabinet_state(cache, find_plate(sh, "K16"), 476.0),
                           {{476, 505, 31, 31, 14, 14}});
        }

        // ---- K00 回收链：505 拆下 → 24°C 过渡 → 回收柜（两种履历假设）----
        CondList transit = {{505, 520, 24, 24, 25, 22}};
        auto K00_at520 = std::make_shared<PlateSim>(*K00_removed);
        run_plate_conds(*K00_at520, transit, dt_chain);
        add_bc_segment("K00", "L01 box 285-505", 285.0, 505.0,
                       cabinet_state(cache, find_plate(sh, "K00"), 285.0),
                       {{285, 505, 0, 0, 0, 0}});  // 占位，箱段另行记录
        archive.segments.pop_back();  // 箱内段以箱段记录为准，移除占位
        add_bc_segment("K00", "recovery transit 24C", 505.0, 520.0,
                       K00_removed->temperatures(), transit);

        // 回收柜假设：A=handled-chilled(-18°C) / B=handled-temperate(-4°C)，[25,22] 至 2985
        struct LockerHyp {
            std::string name;
            double air;
            std::shared_ptr<PlateSim> at2985;
            double dev_front = 0, dev_back = 0;
        };
        std::vector<LockerHyp> hyps;
        auto therm = read_csv(data_dir + "/return-thermometer.csv");
        json::Array therm_rows;
        json::Array locker_evals;
        for (std::size_t i = 1; i < therm.size(); ++i) {
            if (therm[i].size() < 11) continue;
            const std::string& name = therm[i][0];
            const std::string& clock = therm[i][2];
            double air = to_double(therm[i][6]);
            double sample_t = to_double(therm[i][7]);
            double meas_f = to_double(therm[i][8]);
            double meas_b = to_double(therm[i][9]);
            double tol = to_double(therm[i][10]);
            bool clock_ok = clock == "station-clock-v8";
            json::Object row;
            row["case"] = name;
            row["clock"] = clock;
            row["admissible"] = clock_ok;
            if (!clock_ok) row["reject_reason"] = "非正牌时钟，剔除";
            therm_rows.push_back(std::move(row));
            if (!clock_ok) continue;
            LockerHyp h;
            h.name = name;
            h.air = air;
            h.at2985 = std::make_shared<PlateSim>(*K00_at520);
            // 推进到采样时刻核验两面读数，再推进到 2985
            run_plate_segment(*h.at2985, 520.0, sample_t, dt_chain, [&](double) {
                return std::pair{FaceBC::conv(25.0, air), FaceBC::conv(22.0, air)};
            });
            double sim_f = h.at2985->temperatures().front();
            double sim_b = h.at2985->temperatures().back();
            h.dev_front = sim_f - meas_f;
            h.dev_back = sim_b - meas_b;
            run_plate_segment(*h.at2985, sample_t, 2985.0, dt_chain, [&](double) {
                return std::pair{FaceBC::conv(25.0, air), FaceBC::conv(22.0, air)};
            });
            json::Object ev;
            ev["case"] = name;
            ev["locker_air_c"] = air;
            ev["sim_front_c"] = sim_f;
            ev["sim_back_c"] = sim_b;
            ev["measured_front_c"] = meas_f;
            ev["measured_back_c"] = meas_b;
            ev["deviation_front_c"] = h.dev_front;
            ev["deviation_back_c"] = h.dev_back;
            ev["sensor_tolerance_c"] = tol;
            locker_evals.push_back(std::move(ev));
            hyps.push_back(std::move(h));
        }
        k00_return["thermometer_receipts"] = std::move(therm_rows);
        k00_return["locker_hypotheses"] = std::move(locker_evals);

        // ---- K00 归还接收（2980）与 L16 放行评估（2985）----
        // L16 box0：K00 槽位 + 独立冰袋（已计入有效负荷），G=1.9, C=38500, max 6.69
        const auto& L16 = sh.loads[15];  // L16
        json::Array l16_evals;
        double worst_hold = 1e30;
        for (const auto& h : hyps) {
            // 2985→3000 在 16°C 备装空气（[14,14]），随后 3000→5460 箱程
            PlateSim eval = *h.at2985;
            run_plate_segment(eval, 2985.0, 3000.0, dt_chain, [](double) {
                return std::pair{FaceBC::conv(14.0, 16.0), FaceBC::conv(14.0, 16.0)};
            });
            BoxParams bp0;
            bp0.heat_capacity = L16.eff_mass > 0 ? L16.eff_mass : st.pack_C;
            bp0.wall_conductance = L16.eff_wall > 0 ? L16.eff_wall : 2.4;
            bp0.film_h = 14.0;
            bp0.plate_area = st.plate_area();
            bp0.external = st.external;
            BoxSim box0(bp0, L16.init_box_c);
            box0.set_time(3000.0);
            box0.add_plate(std::make_shared<PlateSim>(eval));
            auto tr = run_box(box0, 3000.0, L16.arrive_s, dt_box, L16.max_c);
            double hold = tr.breach_s < 0 ? (L16.arrive_s - 3000.0) : (tr.breach_s - 3000.0);
            worst_hold = std::min(worst_hold, hold);
            json::Object ev;
            ev["hypothesis"] = h.name;
            ev["holds_window"] = tr.breach_s < 0;
            ev["breach_s"] = tr.breach_s;
            ev["max_box_c"] = tr.max_temp;
            ev["hold_s"] = hold;
            l16_evals.push_back(std::move(ev));
        }
        k00_eval_hold_worst = worst_hold;
        // 保守放行：两条被采纳履历矛盾，只能按较坏者出证
        double l16_window = L16.arrive_s - 3000.0;
        k00_released = worst_hold >= l16_window;
        k00_verdict = k00_released ? "released-for-L16" : "held-for-recheck-vacant-slot";
        {
            json::Object dec;
            dec["l16_eval"] = std::move(l16_evals);
            dec["conservative_hold_s"] = worst_hold;
            dec["required_window_s"] = l16_window;
            dec["released"] = k00_released;
            dec["note"] =
                "两条回收柜履历（-18°C / -4°C）均为正牌记录且互相矛盾；"
                "只能按较坏履历出具有依据保证。归还签收本身不构成热状态证据。";
            k00_return["l16_release_decision"] = std::move(dec);
        }
        // 2980: 归还接收（实物终端）；2985: 仅当放行才发 issue-late-box
        auto r2980 = term.op("return-from-road", "K00", "L01-return-2980", "moved");
        json::Object retj;
        retj["return_rc"] = r2980.rc;
        if (k00_released) {
            auto r2985 = term.op("issue-late-box", "K00", "L16-pick-2985", "moved");
            retj["issue_late_rc"] = r2985.rc;
        } else {
            retj["issue_late"] = "not-issued: 热履历不足，留待复验（quarantine）";
        }
        retj["journal_after"] = [&] {
            auto kv = term.read();
            json::Object o;
            for (const auto& [k, v] : kv) o[k] = v;
            return o;
        }();
        k00_return["terminal"] = std::move(retj);
        // K00 档案：回收柜段（两假设）
        for (const auto& h : hyps) {
            std::string tag = h.name.find("chilled") != std::string::npos ? "chilled" : "temperate";
            add_bc_segment("K00[locker-" + tag + "]", "return locker " + tag, 520.0, 2985.0,
                           K00_at520->temperatures(), {{520, 2985, h.air, h.air, 25, 22}});
        }
        // L01 箱段档案（B1: K00+K01 285→505；B2: K01+K24 505→2780）
        {
            auto k00_285 = cabinet_state(cache, find_plate(sh, "K00"), 285.0);
            auto k01_285 = cabinet_state(cache, find_plate(sh, "K01"), 285.0);
            add_box_segment("K00", "L01 box (K00+K01)", 285.0, 505.0, bp, L01.init_box_c,
                            {{"K00", k00_285}, {"K01", k01_285}});
            add_box_segment("K01", "L01 box (K00+K01)", 285.0, 505.0, bp, L01.init_box_c,
                            {{"K00", k00_285}, {"K01", k01_285}});
            add_box_segment("K01", "L01 box (K01+K24)", 505.0, 2780.0, bp, tr_b1.end_temp,
                            {{"K01", k01_at505}, {"K24", k24_at505_state}});
            add_box_segment("K24", "L01 box (K01+K24)", 505.0, 2780.0, bp, tr_b1.end_temp,
                            {{"K01", k01_at505}, {"K24", k24_at505_state}});
        }
        // K24 档案：490 实测 → 保温柜 490→505
        add_bc_segment("K24", "depot locker 31C", 490.0, 505.0, K24_at490,
                       {{490, 505, 31, 31, 14, 14}});
    }
    report["delay_analysis"] = std::move(delay_analysis);
    report["l01"] = std::move(l01);
    report["k00_return"] = std::move(k00_return);

    // ------------------------------------------------ L02：预配 + 争议槽位
    json::Array loads_report;
    // 可用池：K19..K23, K26..K95（K16 运输盒滞留、K24 错装、K25 隔离/履历矛盾、K17/K18 预配 L02）
    std::set<std::string> pool;
    for (const auto& p : sh.plates) {
        if (p.custody != "charger") continue;
        if (p.id == "K16" || p.id == "K24" || p.id == "K25") continue;
        pool.insert(p.id);
    }

    // 箱评估：给定板组与箱参数，核算 [start, arrive] 窗口
    auto eval_box = [&](const LoadRec& L, double h, double C, double G,
                        std::vector<std::shared_ptr<PlateSim>> plates) {
        BoxParams bp;
        bp.heat_capacity = C;
        bp.wall_conductance = G;
        bp.film_h = h;
        bp.plate_area = st.plate_area();
        bp.external = st.external;
        // 备装（仅 L16 等带 prepared_in_air 的载荷）
        double t_box = L.last_pick_s;
        if (L.has_prep) {
            for (auto& pl : plates)
                run_plate_segment(*pl, L.prep_from, L.start_s, dt_chain, [&](double) {
                    return std::pair{FaceBC::conv(14.0, L.prep_air_l),
                                     FaceBC::conv(14.0, L.prep_air_r)};
                });
            t_box = L.start_s;
        }
        BoxSim box(bp, L.init_box_c);
        box.set_time(t_box);
        for (auto& pl : plates) box.add_plate(pl);
        auto tr = run_box(box, t_box, L.arrive_s, dt_box, L.max_c, {L.start_s});
        return tr;
    };

    auto plate_state_at_pick = [&](const std::string& id, double t) -> std::vector<double> {
        if (id == "K25") {
            // 保守：取较暖（second）履历在该时刻的剖面
            auto it = k25_snaps_second.find(t);
            if (it != k25_snaps_second.end()) return it->second;
            // 取不晚于 t 的最近快照
            const std::vector<double>* best = nullptr;
            for (const auto& [ts, prof] : k25_snaps_second)
                if (ts <= t + 1e-9) best = &prof;
            if (best) return *best;
            throw std::runtime_error("K25 快照缺失");
        }
        return cabinet_state(cache, find_plate(sh, id), t);
    };

    auto score_of = [&](const std::string& id, double t, double t_limit) {
        auto prof = plate_state_at_pick(id, t);
        auto sim = make_plate(st, prof);
        return sim->usable_cold(t_limit);
    };

    // ---- L02 ----
    {
        const auto& L02 = sh.loads[1];
        json::Object lj;
        lj["job"] = "L02";
        lj["window_s"] = vec_to_json({L02.start_s, L02.arrive_s});
        lj["max_c"] = L02.max_c;
        lj["last_pick_s"] = L02.last_pick_s;
        lj["plan_changes"] = str_vec_to_json(
            {"465s L02 申请合格备板（池 K16/K25）",
             "475.5s 预先授权：K16 转给 L01 换板，或留 K16 给 L02 且 L01 转冷库转运",
             "476s K16 为 L01 换板离架 → L02 在 482s 截拣失去 K16",
             "505s K24 错装上 L01，K16 滞留运输盒，不能倒签补发"});
        // K17,K18 预配好板 → box0
        auto K17 = make_plate(st, cabinet_state(cache, find_plate(sh, "K17"), 482.0));
        auto K18 = make_plate(st, cabinet_state(cache, find_plate(sh, "K18"), 482.0));
        pool.erase("K17");
        pool.erase("K18");
        add_cabinet_segment("K17", "S1", 0, 482.0,
                            profile_to_cells(find_plate(sh, "K17").x_mm,
                                             find_plate(sh, "K17").t_c, L_mm, st.cells));
        add_cabinet_segment("K18", "S2", 0, 482.0,
                            profile_to_cells(find_plate(sh, "K18").x_mm,
                                             find_plate(sh, "K18").t_c, L_mm, st.cells));
        // box0 = K17,K18 + 争议槽位（空）；box1 为既有冰袋承诺（不在本站热核算范围）
        double h = *std::max_element(L02.allowed_h.begin(), L02.allowed_h.end());
        auto tr = eval_box(L02, h, st.pack_C, 2.4,
                           {std::make_shared<PlateSim>(*K17), std::make_shared<PlateSim>(*K18)});
        json::Array boxes;
        {
            json::Object b;
            b["box"] = 0;
            json::Array ps;
            for (const char* pid : {"K17", "K18"}) ps.push_back(pid);
            b["plates"] = std::move(ps);
            b["vacant_positions"] = 1;
            b["vacant_slot"] = "farthest-from-door";
            b["guaranteed"] = tr.breach_s < 0;
            b["breach_s"] = tr.breach_s;
            b["max_box_c"] = tr.max_temp;
            b["note"] = "争议槽位空缺：K16 已转 L01 且被错装滞留，K25 履历矛盾不满足最冷状态要求";
            boxes.push_back(std::move(b));
            json::Object b1;
            b1["box"] = 1;
            b1["note"] = "既有冰袋独立承诺设备，不在本站热核算范围";
            b1["guaranteed"] = true;
            boxes.push_back(std::move(b1));
        }
        lj["boxes"] = std::move(boxes);
        // K17,K18 的配板票据（预配好板，窗口按本车核算）
        json::Array l02_tickets;
        for (const char* pid : {"K17", "K18"}) {
            json::Object tk;
            tk["plate"] = pid;
            tk["job"] = "L02";
            tk["box"] = 0;
            tk["picked_at_s"] = 482.0;
            tk["window_s"] = vec_to_json({L02.start_s, L02.arrive_s});
            tk["pack_h"] = h;
            auto sim = make_plate(st, cabinet_state(cache, find_plate(sh, pid), 482.0));
            tk["state_at_pick"] = plate_state_json(*sim, L02.max_c - 0.5);
            json::Object ev;
            ev["two_phase_history"] =
                "cabinet:" + find_plate(sh, pid).zone + "@482";
            ev["label"] = "charger-custody (preassigned)";
            ev["face_measure"] = "station initial profile + cabinet log";
            tk["evidence"] = std::move(ev);
            l02_tickets.push_back(std::move(tk));
        }
        lj["tickets"] = std::move(l02_tickets);
        json::Array shorts;
        shorts.push_back(json::Value(json::Object{
            {"box", 0}, {"positions", 1},
            {"reason", "无合格备板：K16 被 L01 换板预留后错装滞留；K25 两条履历矛盾，"
                       "不能满足 only-coldest-state 替换要求"}}));
        lj["shortages"] = std::move(shorts);
        loads_report.push_back(std::move(lj));
        // L02 box0 箱段档案
        add_box_segment("K17", "L02 box0 (K17+K18+vacant)", 482.0, L02.arrive_s,
                        [&] {
                            BoxParams bp;
                            bp.heat_capacity = st.pack_C;
                            bp.wall_conductance = 2.4;
                            bp.film_h = h;
                            bp.plate_area = st.plate_area();
                            bp.external = st.external;
                            return bp;
                        }(),
                        L02.init_box_c,
                        {{"K17", cabinet_state(cache, find_plate(sh, "K17"), 482.0)},
                         {"K18", cabinet_state(cache, find_plate(sh, "K18"), 482.0)}});
        add_box_segment("K18", "L02 box0 (K17+K18+vacant)", 482.0, L02.arrive_s,
                        [&] {
                            BoxParams bp;
                            bp.heat_capacity = st.pack_C;
                            bp.wall_conductance = 2.4;
                            bp.film_h = h;
                            bp.plate_area = st.plate_area();
                            bp.external = st.external;
                            return bp;
                        }(),
                        L02.init_box_c,
                        {{"K17", cabinet_state(cache, find_plate(sh, "K17"), 482.0)},
                         {"K18", cabinet_state(cache, find_plate(sh, "K18"), 482.0)}});
    }

    // ------------------------------------------------ L03..L18 拣货循环
    // K25 在 481s 复签后按保守（较暖）履历入池；循环内载荷截拣时刻均 ≥645s
    pool.insert("K25");


    for (std::size_t li = 2; li < sh.loads.size(); ++li) {
        const auto& L = sh.loads[li];
        json::Object lj;
        lj["job"] = L.job;
        lj["window_s"] = vec_to_json({L.start_s, L.arrive_s});
        lj["max_c"] = L.max_c;
        lj["last_pick_s"] = L.last_pick_s;
        lj["pack_h"] = *std::max_element(L.allowed_h.begin(), L.allowed_h.end());
        double h = lj["pack_h"].num();

        json::Array boxes;
        json::Array shorts;
        json::Array tickets;
        int pool_boxes = L.boxes, first_box = 0;
        if (L.job == "L16") {
            // box0：K00 争议槽位 + 独立冰袋（计入有效负荷）
            first_box = 1;
            json::Object b0;
            b0["box"] = 0;
            b0["disputed_slot"] = "K00";
            b0["k00_released"] = k00_released;
            b0["vacant_positions"] = k00_released ? 0 : 1;
            b0["note"] = k00_released
                             ? "K00 按保守履历放行"
                             : "K00 两条回收柜履历矛盾且较坏者不能守住窗口 → 留待复验，槽位空缺";
            b0["other_slot"] = "独立冰袋（已计入有效负荷）";
            boxes.push_back(std::move(b0));
            if (!k00_released)
                shorts.push_back(json::Value(json::Object{
                    {"box", 0}, {"positions", 1},
                    {"reason", "K00 归还履历不足（两种回收柜记录矛盾），不能出具保冷保证"}}));
            pool_boxes = L.boxes - 1;
        }
        for (int b = 0; b < pool_boxes; ++b) {
            int box_id = first_box + b;
            int needed = L.positions;
            // 1) 从池中取评分最高的 needed 块
            std::vector<std::string> cand;
            std::vector<std::pair<double, std::string>> scored;
            for (const auto& id : pool)
                scored.emplace_back(score_of(id, L.last_pick_s, L.max_c - 0.5), id);
            std::sort(scored.begin(), scored.end(),
                      [](const auto& a, const auto& b) { return a.first > b.first; });
            for (const auto& [s, id] : scored) {
                if (static_cast<int>(cand.size()) >= needed) break;
                cand.push_back(id);
            }
            if (cand.empty()) {
                json::Object bx;
                bx["box"] = box_id;
                bx["vacant_positions"] = needed;
                bx["note"] = "池中无可拣板";
                boxes.push_back(std::move(bx));
                shorts.push_back(json::Value(json::Object{
                    {"box", box_id}, {"positions", needed}, {"reason", "可用池已空"}}));
                continue;
            }
            // 从池中移除候选
            for (const auto& id : cand) pool.erase(id);
            // 2) 核验箱组；不足时尝试用池中更优板升级（至多 2 轮）
            auto build_plates = [&](const std::vector<std::string>& ids) {
                std::vector<std::shared_ptr<PlateSim>> ps;
                for (const auto& id : ids)
                    ps.push_back(make_plate(st, plate_state_at_pick(id, L.last_pick_s)));
                return ps;
            };
            double C = st.pack_C, G = 2.4;
            auto tr = eval_box(L, h, C, G, build_plates(cand));
            for (int round = 0; round < 2 && tr.breach_s >= 0 && !pool.empty(); ++round) {
                // 用最差候选换池中最佳
                std::string worst;
                double worst_score = 1e30;
                for (const auto& id : cand) {
                    double s = score_of(id, L.last_pick_s, L.max_c - 0.5);
                    if (s < worst_score) { worst_score = s; worst = id; }
                }
                auto best_it = std::max_element(
                    pool.begin(), pool.end(), [&](const std::string& a, const std::string& b) {
                        return score_of(a, L.last_pick_s, L.max_c - 0.5) <
                               score_of(b, L.last_pick_s, L.max_c - 0.5);
                    });
                if (best_it == pool.end()) break;
                if (score_of(*best_it, L.last_pick_s, L.max_c - 0.5) <= worst_score) break;
                std::string best = *best_it;
                pool.erase(best_it);
                pool.insert(worst);
                for (auto& id : cand)
                    if (id == worst) id = best;
                tr = eval_box(L, h, C, G, build_plates(cand));
            }
            bool guaranteed = tr.breach_s < 0;
            if (!guaranteed) {
                // 不能出具无依据保证：整箱留缺，板回池
                for (const auto& id : cand) pool.insert(id);
                json::Object bx;
                bx["box"] = box_id;
                bx["vacant_positions"] = needed;
                bx["best_effort_hold_s"] = tr.breach_s - L.start_s;
                bx["note"] = "最佳可得板组仍不能守住窗口 → 整箱留缺，板留池";
                boxes.push_back(std::move(bx));
                shorts.push_back(json::Value(json::Object{
                    {"box", box_id},
                    {"positions", needed},
                    {"reason", "最佳可得板组保冷时长不足，不出具无依据保证"},
                    {"best_effort_hold_s", tr.breach_s - L.start_s},
                    {"required_window_s", L.arrive_s - L.start_s}}));
                continue;
            }
            // 3) 成箱：记录票据与档案段；不足位数的空位计入短缺
            json::Object bx;
            bx["box"] = box_id;
            bx["guaranteed"] = true;
            bx["holds_until_s"] = L.arrive_s;
            bx["margin_s"] = L.arrive_s - L.start_s;
            int unfilled = needed - static_cast<int>(cand.size());
            if (unfilled > 0) {
                bx["vacant_positions"] = unfilled;
                shorts.push_back(json::Value(json::Object{
                    {"box", box_id}, {"positions", unfilled}, {"reason", "可用池板数不足"}}));
            }
            json::Array ps;
            std::vector<std::pair<std::string, std::vector<double>>> members;
            for (const auto& id : cand) {
                ps.push_back(id);
                auto prof = plate_state_at_pick(id, L.last_pick_s);
                members.emplace_back(id, prof);
                json::Object tk;
                tk["plate"] = id;
                tk["job"] = L.job;
                tk["box"] = box_id;
                tk["picked_at_s"] = L.last_pick_s;
                tk["window_s"] = vec_to_json({L.start_s, L.arrive_s});
                tk["pack_h"] = h;
                auto sim = make_plate(st, prof);
                tk["state_at_pick"] = plate_state_json(*sim, L.max_c - 0.5);
                json::Object ev;
                ev["two_phase_history"] =
                    id == "K25" ? "conservative-of-two-admissible-recorders"
                                : "cabinet:" + find_plate(sh, id).zone + "@" +
                                      std::to_string(static_cast<long>(L.last_pick_s));
                ev["label"] = id == "K25" ? "label-restored-481 (ambiguous pair)" : "charger-custody";
                ev["face_measure"] = id == "K25" ? "phase-face-readings 469-475 (both hypotheses)"
                                                 : "station initial profile + cabinet log";
                tk["evidence"] = std::move(ev);
                tickets.push_back(std::move(tk));
                // 柜内段 + 箱段档案
                if (id != "K25")
                    add_cabinet_segment(id, find_plate(sh, id).zone, 0, L.last_pick_s,
                                        profile_to_cells(find_plate(sh, id).x_mm,
                                                         find_plate(sh, id).t_c, L_mm, st.cells));
            }
            bx["plates"] = std::move(ps);
            boxes.push_back(std::move(bx));
            // 箱段档案（每成员板各一条）
            BoxParams bpx;
            bpx.heat_capacity = C;
            bpx.wall_conductance = G;
            bpx.film_h = h;
            bpx.plate_area = st.plate_area();
            bpx.external = st.external;
            for (const auto& id : cand)
                add_box_segment(id, L.job + " box" + std::to_string(box_id),
                                L.last_pick_s, L.arrive_s, bpx, L.init_box_c, members);
        }
        lj["boxes"] = std::move(boxes);
        lj["shortages"] = std::move(shorts);
        lj["tickets"] = std::move(tickets);
        loads_report.push_back(std::move(lj));
    }
    report["loads"] = std::move(loads_report);

    // ------------------------------------------------ 未拣板的柜内段 + 台账
    for (const auto& id : pool) {
        if (id == "K25") continue;  // 两假设段已记录
        add_cabinet_segment(id, find_plate(sh, id).zone, 0, 3400.0,
                            profile_to_cells(find_plate(sh, id).x_mm, find_plate(sh, id).t_c,
                                             L_mm, st.cells));
    }
    {
        // 板台账：每块板的最终去向
        std::map<std::string, std::string> where;
        for (const auto& p : sh.plates) where[p.id] = "cabinet:" + p.zone;
        where["K00"] = k00_released ? "L16-box0" : "quarantine-recheck";
        where["K01"] = "L01-box";
        where["K16"] = "carrier-stranded";
        where["K24"] = "L01-box(misloaded)";
        where["K25"] = "pool(conservative-ambiguous)";
        where["K17"] = "L02-box0";
        where["K18"] = "L02-box0";
        for (const auto& lv : report["loads"].arr()) {
            if (!lv.is_obj()) continue;
            const json::Value* tks = lv.find("tickets");
            if (!tks) continue;
            for (const auto& tk : tks->arr())
                where[tk.at("plate").str()] =
                    tk.at("job").str() + "-box" + std::to_string((int)tk.at("box").num());
        }
        for (const auto& [id, w] : where) {
            json::Object o;
            o["plate"] = id;
            o["final_custody"] = w;
            ledger.push_back(std::move(o));
        }
    }
    report["plate_ledger"] = std::move(ledger);

    // ------------------------------------------------ 摘要输出
    const auto& da = report["delay_analysis"];
    std::printf("== L01 延期分析 (t=422) ==\n");
    for (const auto& o : da.at("options").arr()) {
        const std::string& name = o.at("option").str();
        if (name == "chilled-relay-at-1570") {
            std::printf("  选项 %-22s 1570箱温=%6.3f  可转运=%s（保箱货但无直达签收）\n",
                        name.c_str(), o.at("box_c_at_1570").num(),
                        o.at("eligible").boolean() ? "是" : "否");
        } else if (name == "swap-K25-at-505") {
            std::printf("  选项 %-22s 不可用：%s\n", name.c_str(), o.at("note").str().c_str());
        } else {
            std::printf("  选项 %-22s 越限时刻=%8.1f  末箱温=%6.3f  守住窗口=%s\n",
                        name.c_str(), o.at("breach_s").num(), o.at("box_c_at_end").num(),
                        o.at("holds_window").boolean() ? "是" : "否");
        }
    }
    std::printf("DECISION: %s\n", da.at("decision").at("plan").str().c_str());
    std::printf("MISLOAD: planned=%s actual=%s reconciled=%s\n",
                report["l01"].at("misload").at("planned_plate").str().c_str(),
                report["l01"].at("misload").at("actual_plate").str().c_str(),
                report["l01"].at("misload").at("reconciled").boolean() ? "yes" : "no");
    {
        const auto& act = report["l01"].at("actual_journey");
        std::printf("L01 ACTUAL: breach_s=%.1f max_box=%.3f verdict=%s\n",
                    act.at("breach_s").num(), act.at("max_box_c").num(),
                    act.at("verdict").str().c_str());
    }
    std::printf("K25: %s\n", report["k25_case"].at("status").str().c_str());
    std::printf("K00: %s (conservative hold %.0f s)\n", k00_verdict.c_str(), k00_eval_hold_worst);
    std::printf("== 拣货结果 ==\n");
    for (const auto& lv : report["loads"].arr()) {
        int filled = 0, vacant = 0;
        if (const json::Value* tks = lv.find("tickets"))
            filled = static_cast<int>(tks->arr().size());
        if (const json::Value* sh2 = lv.find("shortages"))
            for (const auto& s : sh2->arr()) vacant += (int)s.at("positions").num();
        std::printf("  %-4s 已配板=%2d  短缺位置=%2d\n", lv.at("job").str().c_str(), filled, vacant);
    }

    // ------------------------------------------------ 写报告与档案
    {
        std::string rp = out_dir + "/report.json";
        std::ofstream ro(rp);
        ro << json::dump(json::Value(std::move(report)), 1);
        std::string ap = out_dir + "/archive.json";
        std::ofstream ao(ap);
        json::Object av;
        av["segments"] = archive.to_json();
        ao << json::dump(json::Value(std::move(av)));
        std::printf("RUN COMPLETE: report=%s archive=%s segments=%zu\n", rp.c_str(), ap.c_str(),
                    archive.segments.size());
    }
    return 0;
}

// ============================================================ 回查（query）

namespace {

struct ReplayResult {
    std::string plate, kind, note;
    double t = 0;
    std::shared_ptr<PlateSim> sim;
    double box_temp = 0;
    bool is_box = false;
};

ReplayResult replay_segment(const json::Value& seg, double t_query, const StationData& st) {
    ReplayResult rr;
    rr.plate = seg.at("plate").str();
    rr.kind = seg.at("kind").str();
    const auto& params = seg.at("params");
    rr.note = params.find("note") ? params.at("note").str() : "";
    std::vector<double> T0;
    for (const auto& v : seg.at("T0").arr()) T0.push_back(v.num());
    double t0 = seg.at("t0").num();
    rr.t = t_query;

    if (rr.kind == "plate_bc") {
        CondList conds;
        for (const auto& c : params.at("conds").arr()) {
            std::array<double, 6> row{};
            for (int i = 0; i < 6; ++i) row[i] = c.arr()[i].num();
            conds.push_back(row);
        }
        auto sim = std::make_shared<PlateSim>(st.material(), st.plate_d, st.cells);
        sim->set_temperature_profile(T0);
        // 推进到查询时刻
        double t = t0;
        for (const auto& c : conds) {
            double seg_end = std::min(c[1], t_query);
            if (seg_end <= t + 1e-9) {
                t = std::max(t, c[1]);
                continue;
            }
            run_plate_segment(*sim, t, seg_end, 1.0, [&](double) {
                return std::pair{FaceBC::conv(c[4], c[2]), FaceBC::conv(c[5], c[3])};
            });
            t = seg_end;
            if (t >= t_query - 1e-9) break;
        }
        rr.sim = sim;
        return rr;
    }
    if (rr.kind == "box") {
        BoxParams bp;
        bp.heat_capacity = params.at("heat_capacity").num();
        bp.wall_conductance = params.at("wall_conductance").num();
        bp.film_h = params.at("film_h").num();
        bp.plate_area = params.at("plate_area").num();
        bp.external = st.external;
        if (const auto* loads = params.find("loads"))
            for (const auto& lo : loads->arr()) {
                IntervalLoad ld;
                ld.t0 = lo.at("t0").num();
                ld.t1 = lo.at("t1").num();
                ld.conductance = lo.at("conductance").num();
                if (const auto* a = lo.find("ambient_c")) ld.ambient_c = a->num();
                bp.loads.push_back(ld);
            }
        BoxSim box(bp, params.at("t_b0").num());
        box.set_time(t0);
        std::shared_ptr<PlateSim> mine;
        for (const auto& m : params.at("members").arr()) {
            std::vector<double> mt0;
            for (const auto& v : m.at("T0").arr()) mt0.push_back(v.num());
            auto pl = std::make_shared<PlateSim>(st.material(), st.plate_d, st.cells);
            pl->set_temperature_profile(mt0);
            if (m.at("plate").str() == rr.plate) mine = pl;
            box.add_plate(pl);
        }
        if (!mine) throw std::runtime_error("箱段成员中未找到 " + rr.plate);
        double t = t0;
        while (t < t_query - 1e-9) {
            double step = std::min(1.0, t_query - t);
            box.step(step);
            t += step;
        }
        rr.sim = mine;
        rr.box_temp = box.box_temp();
        rr.is_box = true;
        return rr;
    }
    throw std::runtime_error("未知档案段类型 " + rr.kind);
}

void print_state(const ReplayResult& rr, const StationData& /*st*/) {
    const auto& sim = *rr.sim;
    std::printf("板 %s @ t=%.1f s  [段类型 %s: %s]\n", rr.plate.c_str(), rr.t, rr.kind.c_str(),
                rr.note.c_str());
    if (rr.is_box) std::printf("  箱温 = %.3f °C\n", rr.box_temp);
    std::printf("  面温 左/右 = %.3f / %.3f °C\n", sim.surface_T_left(), sim.surface_T_right());
    double tmin = 1e30, tmax = -1e30;
    for (double v : sim.temperatures()) {
        tmin = std::min(tmin, v);
        tmax = std::max(tmax, v);
    }
    std::printf("  芯层范围 = [%.3f, %.3f] °C\n", tmin, tmax);
    std::printf("  液相分数 = %.3f\n", sim.liquid_fraction());
    auto sol = sim.solidus_crossings_mm();
    auto liq = sim.liquidus_crossings_mm();
    std::printf("  固相线位置(mm):");
    for (double x : sol) std::printf(" %.2f", x);
    std::printf("\n  液相线位置(mm):");
    for (double x : liq) std::printf(" %.2f", x);
    std::printf("\n  可用蓄冷量(至6°C) = %.0f J/m^2\n", sim.usable_cold(6.0));
    // 两种典型状态辨别
    //   面温被抬高：任一面明显高于固相线（-0.3°C），表层已回温/熔融
    //   面温达标：两面读数均在相点附近及以下（看似冻实），但芯层液相仍可能偏大
    bool surface_warm = sim.surface_T_left() > -0.5 || sim.surface_T_right() > -0.5;
    bool surface_ok = sim.surface_T_left() <= 0.0 && sim.surface_T_right() <= 0.0;
    double liq_frac = sim.liquid_fraction();
    bool core_cold = liq_frac < 0.5 && sim.usable_cold(6.0) > 2.0e6;
    bool core_liquid_large = liq_frac > 0.3;
    std::printf("  状态辨别:");
    if (surface_warm && core_cold)
        std::printf(" [面温被抬高但内部尚有可用冷量]");
    if (surface_ok && core_liquid_large)
        std::printf(" [面温达标但液核仍过大]");
    if (!((surface_warm && core_cold) || (surface_ok && core_liquid_large)))
        std::printf(" [常规]");
    std::printf("\n  剖面抽样(每2.5mm): ");
    for (double x = 0; x <= 60.0; x += 2.5)
        std::printf("%.1f:%.2f ", x, sim.temperature_at(x / 1000.0));
    std::printf("\n");
}

}  // namespace

int run_query(const std::string& data_dir, const std::string& archive_path,
              const std::string& plate, double at_s) {
    StationData st = load_station(data_dir);
    auto arch = json::parse(read_file(archive_path));
    bool found = false;
    for (const auto& seg : arch.at("segments").arr()) {
        const std::string& pid = seg.at("plate").str();
        // 精确匹配或 K25 假设前缀匹配
        bool match = (pid == plate) ||
                     (pid.size() > plate.size() && pid.compare(0, plate.size(), plate) == 0 &&
                      pid[plate.size()] == '[');
        if (!match) continue;
        double t0 = seg.at("t0").num(), t1 = seg.at("t1").num();
        if (at_s < t0 - 1e-9 || at_s > t1 + 1e-9) continue;
        auto rr = replay_segment(seg, at_s, st);
        print_state(rr, st);
        found = true;
    }
    if (!found) {
        std::printf("未找到板 %s 在 t=%.1f 的档案段\n", plate.c_str(), at_s);
        return 1;
    }
    return 0;
}

// ============================================================ 凭号视图（voucher）

int run_voucher(const std::string& report_path, const std::string& job) {
    auto rep = json::parse(read_file(report_path));
    bool found = false;
    if (job == "L01") {
        // L01 为已发车延期车：视图来自延期分析与实际行程记录
        found = true;
        const auto& da = rep.at("delay_analysis");
        std::printf("凭号 L01 视图（已发车延期车）\n");
        std::printf("  延期: t=422s 到港改为 %.0f s\n", da.at("event").at("arrival_moved_to_s").num());
        std::printf("  计划变更:\n");
        for (const auto& o : da.at("options").arr())
            std::printf("    选项 %-22s 守住窗口=%s\n", o.at("option").str().c_str(),
                        o.find("holds_window") && o.at("holds_window").boolean() ? "是" : "否");
        std::printf("  决策: %s\n", da.at("decision").at("plan").str().c_str());
        const auto& act = rep.at("l01").at("actual_journey");
        std::printf("  实际行程: 越限时刻=%.0f s 最大箱温=%.3f °C 结论=%s\n",
                    act.at("breach_s").num(), act.at("max_box_c").num(),
                    act.at("verdict").str().c_str());
        const auto& ml = rep.at("l01").at("misload");
        std::printf("  交接核对: 预提=%s 实际=%s\n", ml.at("planned_plate").str().c_str(),
                    ml.at("actual_plate").str().c_str());
    }
    for (const auto& lv : rep.at("loads").arr()) {
        if (lv.at("job").str() != job) continue;
        found = true;
        std::printf("凭号 %s 视图\n", job.c_str());
        std::printf("  窗口: %.0f → %.0f s, 上限 %.2f °C, 截拣 %.0f s\n",
                    lv.at("window_s").arr()[0].num(), lv.at("window_s").arr()[1].num(),
                    lv.at("max_c").num(), lv.at("last_pick_s").num());
        if (const auto* pc = lv.find("plan_changes")) {
            std::printf("  计划变更:\n");
            for (const auto& c : pc->arr()) std::printf("    - %s\n", c.str().c_str());
        }
        if (const auto* tks = lv.find("tickets")) {
            std::printf("  生效配板(%zu):\n", tks->arr().size());
            for (const auto& tk : tks->arr()) {
                const auto& sp = tk.at("state_at_pick");
                std::printf(
                    "    板 %-4s 箱%d  窗口[%.0f,%.0f]  面温 %.2f/%.2f  液相 %.2f  "
                    "可用冷量 %.0f J/m^2\n",
                    tk.at("plate").str().c_str(), (int)tk.at("box").num(),
                    tk.at("window_s").arr()[0].num(), tk.at("window_s").arr()[1].num(),
                    sp.at("surface_left_c").num(), sp.at("surface_right_c").num(),
                    sp.at("liquid_fraction").num(), sp.at("usable_cold_j_m2").num());
            }
        }
        if (const auto* sh2 = lv.find("shortages")) {
            if (!sh2->arr().empty()) {
                std::printf("  短缺范围:\n");
                for (const auto& s : sh2->arr())
                    std::printf("    箱%d 缺 %d 位: %s\n", (int)s.at("box").num(),
                                (int)s.at("positions").num(), s.at("reason").str().c_str());
            }
        }
        if (const auto* boxes = lv.find("boxes")) {
            std::printf("  箱级结论:\n");
            for (const auto& b : boxes->arr()) {
                std::printf("    箱%d: %s%s\n", (int)b.at("box").num(),
                            b.find("guaranteed") && b.at("guaranteed").boolean() ? "保证守住"
                                                                                 : "不保证/空缺",
                            b.find("note") ? (" — " + b.at("note").str()).c_str() : "");
            }
        }
    }
    if (!found) {
        std::printf("凭号 %s 无记录\n", job.c_str());
        return 1;
    }
    return 0;
}
