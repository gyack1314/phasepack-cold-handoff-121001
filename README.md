# 冷板液核未冻实的交车拣货

## 资料口径

蓄冷板是厚度方向的一维导热问题。材料给定焓值以单位质量计，熔化的温区资料是对车间样片的连续标定。板中心可能与两面温度不同。板套的换热编号以参数包的膜系数区分，柜内两面可分别配置。

`boxes` 是同一车的箱数，`plate_positions` 是每箱的配板要求。箱内负荷的集总热容由包体给出，箱与外界之间的等效漏热为 2.4 W/K；板面与箱内空气耦合，同箱各板面共同影响箱内温度。`allowed_pack_h` 写可用套型的两面膜系数（同值时表示两面相同）。每块板只能对应一次有效配位。前车开出后只在它实际经过的路上交接点换板，替换实物到达后才能办交接。返回件热资料不足时明示留待复验。

独立冷冻参考是近似理想相变的另一块样片，宽面恒温、远端在本观测窗仍为相变温度。参考文件采样位置是从冷面起的毫米。早到的前缘会先使表面以下出现非零冷区，曲线要结合现场焓量检查。unequal-two-face-solid.csv 为同一固态材料的双面已知温度参考，端部 −6°C 和 −12°C，表中给出已知初温和随后变化。

`data/station.json` 是设备及区域参数，`data/shift.json` 是一个交班案例，`data/calibration.json` 和 `data/reference.csv` 是不同于交班数据的独立标定记录。文件均为合成案例。有单位的参数在字段后缀或本说明中给出。记录时段左闭右开，时间原点按各工况的运行开始。观测跨界时按记录的物理时刻解释。标定表含 `case,time_s,location,value`，测量值与工况配套，不代表当班的作业结论。随目录的其它 CSV 保存对应初始采样或现场作业输入。

## 环境与资料检查

Linux x86-64，GCC 12、CMake 3.20 或以上。校准测线查看器读取指定工况，打印采样窗内一个位置的范围及最大幅度出现时刻。CTest 检查两个公开标定文件的观察入口。

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure
./build/inspect_curve data/reference.csv chill-hard 0
```

需要验证查看器的内存安全时，可用同一编译器构建带 AddressSanitizer 的可执行文件，再读取同一份测线。

装车时的货温由各来件给定，途中确实获取的箱温样点可用于核对。冷板没有因箱温读数而改变持有方或确证内部相态。

途中开箱核查是独立热负荷，按给定发生区间记录。送往交接位的板先从站内实际库位交给车上保温套，再在到达窗口交接。离开充冷位时这块板不再可给下一车拣货；缺标识的 K25 在重新核验前只能隔离。

路边热试测线只记录各次试车的箱温，不替代实际交接许可。L01 的 14 W/(m²·K) 为记录的实际包装换热，板的热史以库区和路上实际交接为准。曾以独立工厂标签加封的低温板初始分布在来件给出。

两种重新贴签资产来自独立温度记录器，表面同温但内部状态不相同。测量位置、热历和适用的标签取自板本身，不从同批平均量推断。路上换板接到的是实际已经装车并持续受箱温影响的板。

冷板交接的两个设备源各有物理时刻与收到时刻，roadside-field-readbacks.csv 的现场信息用实际板序号计入箱内。按 plate-cutover.json 识别接手热资料和对应的校准时间。L02 只有一处仍待确认的替换位置，其他标记已齐的套板属于既有出发承诺。

库位和路上实物可用 carrier_scan 查验。读取用 carrier_scan 状态文件 read；操作用 carrier_scan 状态文件 动作 板号 请求号 当前代次 新代次 实物结果。成功后回条丢失与实物未移都返回 75，只有前者推进代次。测试台记录实物，不判断箱温、有效库存或是否应该发出调令。两种重新贴签履历是同一实物的备选，短窗两面记录不能单独区分；正牌回执准时且编号一致时才能采用合法来源。

离站可以实际错装来自独立库位的 K24。它的真实路线从 490 秒出库开始，原从架上取的 K16 仍在运输盒，不能倒签发给 L02。K00 真实拆下后才进入回收。回收测试分别实测两个处理柜的温度条件；仓管收回后，冷链按与这块板同号的热状态重新评估 L16。两面近表层探头的位置是离各材料外表面 0.078125 mm。

包体外温引用 external_temp_c 时，记录折点之间线性插值，末点后维持末值。来件中按具体时间区间记录的开箱或保温套工况优先。

## 蓄冷板交接工具 coldhandoff

`src/` 下的 `coldhandoff` 把充冷柜温度与板的前序履历推算成可交货的保冷时长，并用于出车拣货与实际归还。全部热计算用同一套焓法相变求解器（`src/plate.hpp`）：厚度方向一维有限体积、格心网格、θ 时间格式，以焓为未知量做阻尼牛顿迭代（三对角），理想（锐界面）与过渡温区（糊状区）相变共用同一 T(H) 分段线性求逆，严格守恒。

### 子命令

```sh
# 独立台架校验：相变面位置、焓账、单相空间收敛阶
./build/coldhandoff verify --data data
# 交班案例全流程：延期→换板评估→错装核对→归还复验→拣货与短缺
./build/coldhandoff run --data data --work work --carrier-scan ./build/carrier_scan --out out
# 按板号与采样时刻回查温度剖面与相变区位置（含两种典型状态辨别）
./build/coldhandoff query --data data --archive out/archive.json --plate K25 --at 500
# 按凭号查适用窗口、计划变更、生效配板与短缺范围
./build/coldhandoff voucher --report out/report.json --job L02
```

- `verify` 对照独立标定：chill-hard/chill-soft 的相变面位置对 Neumann 精确解（误差限 0.8 mm），焓账差对可用蓄冷量（限 1%），双面不等温固态参考的空间加密收敛阶（须至少二阶）。
- `run` 输出 `out/report.json`（延期分析、错装核对、K25 复签案、K00 归还复验、各载荷配板票据与短缺范围、板台账）与 `out/archive.json`（每块板的热履历段，供回查重放）。实物交接经 `carrier_scan` 实物台账执行并读回真实状态（代次、回条中断/实物未移的 75 处理、子进程超时重试）。
- 同一实物同一面温读数可能对应两条履历（K25 的冻实芯/液核芯）；缺前序记录或履历矛盾时只按较坏履历出具有依据保证，其余只报告可确认范围。

### 性能与内存安全

96 块板 × 384 单元 × 18 份载荷，从延期请求到拣货调整与原车风险可查：两核 Linux 约 10 s（限 24 s），峰值 RSS 约 27 MiB（限 160 MiB）。同一套资料上的替换与实际归还在 AddressSanitizer 下完成：

```sh
cmake -S . -B build-asan -DCMAKE_BUILD_TYPE=RelWithDebInfo -DCOLDHANDOFF_ASAN=ON
cmake --build build-asan
ASAN_OPTIONS=detect_leaks=1 ./build-asan/coldhandoff run --data data --work work-asan \
    --carrier-scan ./build-asan/carrier_scan --out out-asan
```

ASan 构建对全部目标加 `-no-pie`：GCC 12 的 ASan 与 PIE+ASLR 组合在启动时会间歇性发生影子内存映射冲突（工具链层抖动，非代码缺陷），`-no-pie` 可消除。

### 测试

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure
```

CTest 覆盖：两条标定测线查看、独立台架校验（`verify_bench`）、交班全流程（`shift_run`，限时 24 s）、K25 两履历回查辨别（`query_k25`）。
