<div align="center">

# OpenExplicit

**零外部依赖的开源隐式与显式有限元内核**<br/>
**只要手头有算力——无论是消费级显卡还是多核 CPU——都能直接完成高保真非线性结构计算**

[English](README.en.md) · [演进路线图](ROADMAP.md) · [耦合结构求解器与格式规范](STRUCTURAL.md) · [更新日志](CHANGELOG.md) · [贡献指南](CONTRIBUTING.md)

[![License: MIT](https://img.shields.io/badge/License-MIT-crimson.svg)](LICENSE)
![Version](https://img.shields.io/badge/Release-v3.0.0-0ea5e9)
![C++17](https://img.shields.io/badge/Standard-C%2B%2B17%20%7C%20CUDA%2017-2563eb)
![Zero Dependencies](https://img.shields.io/badge/Dependencies-Zero-059669)
![Backends](https://img.shields.io/badge/Backends-Multi--Thread%20CPU%20%7C%20CUDA%20%7C%20Metal-7c3aed)
[![CI](https://github.com/fhy12130-afk/OpenExplicit/actions/workflows/ci.yml/badge.svg)](https://github.com/fhy12130-afk/OpenExplicit/actions/workflows/ci.yml)

</div>

---

## 从输入卡到计算结果

OpenExplicit 是一个 C++17 隐式与显式有限元求解器。它支持 [LS-DYNA、Abaqus 与 Gmsh 输入](STRUCTURAL.md)，可在多核 CPU 或 CUDA GPU 上求解冲击、爆炸荷载及受损结构残余承载力问题。两种后端共用[单元、本构、接触和耦合代码](src/common/)。CPU 构建只需 CMake 和 C++17 编译器。

仓库随附 12 份工程工况的[生成器](tools/gen_v1_validation_matrix.py)。从[快速开始](#快速开始)编译后，可查看[每个工况的实测结果与误差范围](STRUCTURAL.md#m10-validation-matrix)，或用 `--check-deck` 先检查自己的输入卡。

## M23 · OpenExplicit Desktop v3.0 工程工作站

从 M0 的 CUDA 环境检查到 M23，OpenExplicit 已走过 [24 个里程碑](ROADMAP.md)。[桌面工作站](desktop/README.md)把结构、冲击、抗震与热力分析的建模、预检、求解和结果回放放在同一窗口。

1. 打开**模板工作室**，选择混凝土柱爆炸或轴压、悬臂梁或箱梁、Taylor 铜杆、铅芯橡胶支座、受火柱、Riks 浅拱或软化柱。调整参数后可核对输入卡、节点数、单元数和可用后端。梁与 Riks 支持 `.k` 和 `.inp`。
2. 点击**生成并加入队列**。工作站保存独立输入文件，自动运行 `--check-deck` 和 `--mesh-quality`。默认柱为纯混凝土实体，可选多核 CPU、CUDA 或 Apple Silicon Metal v2 FP32。[模型假设与适用范围](STRUCTURAL.md#m23-engineering-workstation)列出了其他模板的限制。
3. 在**结果与预览**旋转模型，沿 X、Y、Z 剖切，点击表面或截面读取单元号与场值。原生 WebGL2 视口无需第三方 3D 库，可切换至 Canvas 2D。物理帧保持 **1× 真实变形**。色标截断时，画面和 **2× / 4× 透明 PNG** 同时标出显示区间与全场真实极值。

[原生安装包](https://github.com/fhy12130-afk/OpenExplicit/releases)覆盖 Windows x64（MSI）、macOS arm64（DMG）与 Linux x64（AppImage、DEB）。具体版本和校验值以发布页为准。

## M22 · 预载、抗震反应谱与 CUDA 子循环（v2.8.0）

[橡胶垫算例](examples/m22_abaqus_multistep_contact.inp)先静力预压，再对压板施加显式脉冲。Abaqus 输入还支持静力预载后提取预应力模态或做 Riks 追踪，以及单步热传导和热力耦合。[输入说明](STRUCTURAL.md#m22-preload-damping-and-frequency-response)列出了载荷继承、超弹参数、摩擦接触和阻尼的适用范围。

[两层剪切框架](examples/m22_seismic_frame_rsa.k)自带加速度谱和 Rayleigh 阻尼。CPU FP64 前两阶频率为 1.967263 和 5.150362 Hz。用[同一条谱的 CSV](examples/m22_design_spectrum.csv)计算，SRSS 和 CQC 基底剪力为 94.081 和 94.128 kN，节点 30 的 CQC 位移为 37.998 mm。VTU 坐标使用 1× 物理位移。FRF 的每一行记录该频率下幅值最大的平移自由度。

```sh
./build/openexplicit --check-deck examples/m22_abaqus_multistep_contact.inp --json
./build/openexplicit --deck examples/m22_abaqus_multistep_contact.inp --json bearing.json
./build/openexplicit --deck examples/m22_seismic_frame_rsa.k --response-spectrum examples/m22_design_spectrum.csv --spectrum-dir X --spectrum-out rsa.json --vtu roof.vtu
./build/openexplicit --deck examples/m22_seismic_frame_rsa.k --frf 0:10:101 --frf-method modal --frf-out frf.csv
./build/openexplicit --backend cuda --assembly gather --deck examples/m19_graded_subcycle.k --subcycle 8 --json graded.json
```

最后一条命令需要可用的 CUDA 设备。JSON 中的 `eval_savings_pct` 统计减少的单元更新次数。实际加速比需在同一硬件上对比单速率和子循环耗时。新版 CUDA 插件使用 ABI 3，请与同一构建的 CLI 配套使用。

## M21 · R12 实测回归与 Metal GPU v2（v2.6.0）

[五组双精度 R12 实测数据](tests/data/r12_m13_m15_refs.json)来自 ANSYS v221 双进程 MPP 计算。下表列出 OpenExplicit CPU FP64 复算的代表性指标。[完整验收表](STRUCTURAL.md#m21-r12-regression-and-metal-v2)列出全部误差、容差和模型差异。

| 算例 | 指标 | R12 实测 | OpenExplicit | 相对误差 |
|---|---|---:|---:|---:|
| [Taylor 铜杆](examples/m13_taylor_jc.k) | 终长比 | 0.670256 | 0.660162 | 1.506% |
| [桩土 SSI](examples/m13_geotech_ssi.k) | 峰值水平位移 (mm) | 5.16733 | 5.13502 | 0.625% |
| [铅芯支座](examples/m14_lrb_rubber.k) | 终态内能 (J) | 377.536 | 377.697 | 0.0427% |
| [CFRP 撞击](examples/m14_cfrp_impact.k) | 撞击体末速 (m/s) | −143.342 | −145.180 | 1.282% |
| [热膨胀杆](examples/m15_thermal_bar.k) | 节点 9 轴向位移 (mm) | 0.601401 | 0.601402 | 0.000232% |

Metal v2 面向 Apple Silicon 上的显式实体模型。五组 R12 回归使用 CPU FP64。Metal 测试另选显式实体算例，逐项核对各自的 CPU FP32 结果。

| 能力 | Metal v2 |
|---|---|
| 混合实体 | Hex8 (1/2)、Tet4 (10/13，含节点压力投影)、Wedge6 (15) |
| 本构 | 弹性、J2、K&C、CSCM（自动或显式参数、率效应、损伤和侵蚀） |
| 表面与节点 | ConWep、随动压力、无反射边界、点载荷叠加 |
| 运行 | Gather / Atomic、质量缩放、CPU ↔ Metal FP32 续算 |
| 仍需其他后端 | 梁壳、接触、刚体、隐式、多物理场、子循环 |

```sh
./build/openexplicit --backend metal --deck examples/m21_cscm_conwep.k \
  --d3plot d3plot --binout binout0000 --vtu panel.vtu
OPENEXPLICIT_REQUIRE_METAL=1 ctest --test-dir build -R 'test_m(17|21)_' -V
```

## M20 · 结果回放、曲线对账与参数扫描

[Desktop 3.0](desktop/README.md) 可直接播放 `d3plot` 分卷，按 **1× 真实坐标**显示变形和侵蚀后露出的内表面。选择 `d3eigv` 可逐阶查看归一化振型。只有振型有视觉振幅控制。手动调整色标时，图例同时标明显示区间和全场原始范围。

在**曲线对账**中选择两份时程的列和对象，叠加 CSV 或 LS-DYNA ASCII，查看峰值、RMSE、NRMSE、最大绝对误差和冲量误差，导出 CSV 或 SVG。**DOE 扫描**从主文件的数值参数生成一维或二维网格，最多 100 组。生成的模型逐个进入预检队列，全部结束后自动输出 `doe_summary.csv`。

[pyopenexplicit](python/README.md) 支持 Python 3.9 及以上版本。先编译 CLI，再从仓库根目录执行 `python -m pip install ./python`。下例在独立目录运行冲击算例，读取末帧坐标和 LSDA 动能。详见[字段、时间轴与指标定义](STRUCTURAL.md#m20-post-processing-and-automation)。

```python
import pyopenexplicit as oe

job = oe.run_deck("examples/m9_impact.k", "impact", backend="cpu", d3plot=True, binout=True)
plot = oe.D3Plot(job.out_dir / "d3plot")
print(plot.read_state(-1).coords[0])
print(oe.Binout(job.out_dir / "binout0000").read("glstat", "kinetic_energy")[-1])
```

## M19 · 弧长法与显式子循环

[弧长法](STRUCTURAL.md#proportional-static-continuation)用 `NSOLVR=9`、`NSOLVR=6` 或 Abaqus `*STATIC, RIKS` 跟踪极限点后的平衡路径。读取双杆例子的 `nodout.csv` 时，用节点 2 的 `-uy_m` 作横坐标，用 `0.006 × load_factor` 作向下荷载。时间列记录累计弧长。

```sh
./build/openexplicit --deck examples/m19_mises_truss_riks.k --sample-every 1 --db-dir truss --json truss.json
./build/openexplicit --deck examples/m19_mises_truss_riks.inp --pvd path.pvd --plot-every 5 --json path.json
./build/openexplicit --deck examples/m19_graded_subcycle.k --subcycle 8 --json bar.json
```

[显式子循环](STRUCTURAL.md#explicit-cpu-multi-rate-stepping)默认关闭。在 CPU 或 CUDA Gather 实体网格上，可按 CFL 选 2、4、8、16 倍上限。实际分层和单元更新节省比例见 JSON 的 `subcycling`。每步都要求同步输出可能抵消加速。[CUDA 热力与孔压耦合](STRUCTURAL.md#explicit-cuda-coupling)将局部更新保留在设备上。请使用同一构建的 CLI 与 CUDA 插件。

[Case 09 审计](STRUCTURAL.md#m19-case-09-physical-audit)列出九组对照的峰力、挠度、穿透量和冲量。显式设置 SOFT=0 后峰力接近 R12，跨中挠度仍相差约 2.31 mm。原始算例和模型默认值保持不变。

## M18 · Abaqus、Gmsh 与求解前网格体检

CLI 和 [Desktop](desktop/README.md) 按扩展名识别 `.k`、`.key`、`.dyn`、`.inp` 和 `.msh`，不区分大小写。Abaqus 支持单步、指定两步组合、装配实例、弹性与分段塑性等[输入子集](STRUCTURAL.md#m18-mesh-import-and-cfl-diagnostics)。不支持的物理卡会在预检中列出文件和行号。Gmsh ASCII 2.2 / 4.1 可直接体检，裸网格使用参考钢材，求解需指定[材料与边界配置](GMSH.md)。

```sh
./build/openexplicit --check-deck examples/m18_abaqus_cantilever.inp --json
./build/openexplicit --deck examples/m18_abaqus_cantilever.inp --vtu static.vtu
./build/openexplicit --mesh-quality examples/m18_gmsh_beam_v4.msh --json --export-initial-vtu initial.vtu
./build/openexplicit --deck examples/m18_gmsh_beam_v4.msh --gmsh-config examples/m18_gmsh_beam_config.json --json beam.json
```

体检按正的 CFL 时间步排序，列出最慢的 10 个单元。桌面端点击表格行可在原尺度初始网格上标红对应单元。发现翻转或退化单元时请先修复网格。1% 和 5% 增质量预算下的负值 `DT2MS` 仅供评估，程序不会改写输入卡。

## M17 · Apple Silicon 原生 Metal 加速

macOS 默认启用 Metal，使用系统自带的 Metal 和 Foundation 框架，在运行时编译内嵌着色器，无需另装 GPU SDK。在 Apple Silicon 上，可从仓库根目录运行 5,000 个单元的弹性直杆算例。

```sh
cmake -S . -B build_metal -DCMAKE_BUILD_TYPE=Release
cmake --build build_metal --target openexplicit --parallel 4
./build_metal/openexplicit --detect-hardware --json
./build_metal/openexplicit --backend metal --prec fp32 --mesh s --tend 0.020 --vtu bar.vtu
./build_metal/openexplicit --backend metal --deck examples/m17_hex8.k --pvd beam.pvd
```

[桌面工作站](desktop/README.md)选择 **Apple GPU (Metal · FP32)** 后会锁定单精度。顶栏的共享显存数值是 Metal 建议工作集大小。Metal v2 支持上述混合实体与载荷。指定 Metal 时请求 FP64 会报错。含壳、梁、接触或隐式分析的模型可用 `--backend auto` 回退到多线程 CPU。在 M17 的 10 核 **Apple M5** 真机实测（100,000 个 Hex8 × 500 步，`FP32`，含初始化总耗时）中，弹性 Atomic 达 **`6.47 ns/zone-cycle`**（相对 10 线程 CPU `33.27 ns` 提速 **`5.14×`**），J2 弹塑性 Atomic 达 **`7.32 ns/zone-cycle`**（提速 **`5.03×`**），且与 CPU `FP32` 检查点无损双向接续。详见[适用范围、跨后端续算与实机测试](STRUCTURAL.md#m17-apple-silicon-metal)。

## M16 · OpenExplicit Desktop 与便携版求解器

从[发布页](https://github.com/fhy12130-afk/OpenExplicit/releases)选择 Windows x64（MSI 或便携 ZIP）、Linux x64（AppImage、DEB 或 CLI 压缩包）或 macOS arm64（DMG 或 CLI 压缩包）。用 `SHA256SUMS.txt` 核对下载文件。命令行求解器可以独立运行。

[桌面工作站](desktop/README.md)支持中英文切换。拖入输入文件或文件夹，点击红色阻塞项定位原始卡片，确认内存和显存余量后顺序运行。可查看能量和时间步曲线、发送控制命令、旋转原尺度 VTU 网格、用 `dynain` 串联阶段或提交独立输入卡到 SSH 主机。导入专有 `d3dump` / `d3full` 需要用户提供匹配版本的 LS-DYNA 执行单循环重启。

```sh
cmake -S . -B build_portable -DCMAKE_BUILD_TYPE=Release -DOPENEXPLICIT_DYNAMIC_CUDA_PLUGIN=ON
cmake --build build_portable --config Release --target openexplicit --parallel 4
./build_portable/openexplicit --detect-hardware --json
./build_portable/openexplicit --check-deck examples/m9_impact.k --json
./build_portable/openexplicit --peek-lines examples/m9_impact.k:42:2
```

CUDA 动态加载默认关闭，发布构建开启。若构建时检测到 CUDA，保留与 CLI 同目录的 `openexplicit_cuda.dll` 或 `libopenexplicit_cuda.so`。无可用 GPU 时，动态版将 `--backend gpu` 请求切换到 CPU，保留指定线程数，未指定时使用全部逻辑处理器。详见[探测字段、估算权重和插件兼容边界](STRUCTURAL.md#m16-portable-backend-and-inspection)。

## 核心架构与已落地特性（v3.0.0）

```mermaid
flowchart TD
    Studio["Template Studio · 6"] --> Deck
    Gen["12 份验证输入卡<br/>tools/gen_v1_validation_matrix.py"] --> IO
    Deck[".k + dynain / .inp / .msh"] --> IO["预检与解析<br/>src/io"]
    IO --> Core["实体、壳、梁索、离散与刚体<br/>材料、CBIS、接触、载荷<br/>src/common"]
    Core --> CPU["C++17 ThreadPool<br/>FP64 / FP32"]
    Core --> GPU["CUDA 17<br/>FP64 / FP32"]
    Core --> Metal["Metal v2 · 显式混合实体<br/>FP32"]
    CPU --> Output["d3plot · LSDA · ASCII · VTU/PVD · CSV<br/>动态接续 · JSONL 与运行控制"]
    GPU --> Output
    Metal --> Output
    Core --> Implicit["Newton · BFGS · Newmark · HHT<br/>LDLᵀ / PCG · Lanczos<br/>src/implicit"]
    Core <--> Scalars["T · Biot u–p<br/>src/multiphysics"]
    Scalars --> Implicit
    Implicit --> Output
    Implicit --> Eigen["eigout · CSV · d3eigv"]
    Output --> View["WebGL2 / Canvas 2D · XYZ · PNG"]
    Eigen --> View
    Output --> Check["R12 对照与同精度后端对比<br/>test_m10_v1_validation"]
    Ref["SCNet R12.1-190"] --> Check
```

### M15 热传导、热应力与饱和土固结

[受火钢柱](examples/m15_fire_column.k)通过对流和辐射升温，再压下 10 mm 并部分卸载。CPU 双精度回归中，相同压下位移对应的反力从常温的 3.63 MN 降至受火后的 1.23 MN，卸载后一阶频率从 105.05 Hz 降至 44.74 Hz。[饱和土柱](examples/m15_terzaghi_consolidation.k)在 100 kPa 阶跃荷载下从顶面排水，沉降逐渐接近 20 mm。

`SOLN=1` 单独求温度场，`SOLN=2` 启用热膨胀、材料温度折减和塑性生热。孔隙水可独立启用。下面的命令会输出 `thout.csv`、ASCII `thout`、带温度的 d3plot、`poreout.csv` 和带超孔压的 VTU 时序。详见[卡片、单位、验证与适用范围](STRUCTURAL.md#m15-solid-multiphysics)。

```sh
./build/openexplicit --check-deck examples/m15_fire_column.k
./build/openexplicit --deck examples/m15_fire_column.k --db-dir out/fire --db-dt 10 \
  --lsdyna-ascii-dir out/fire --d3plot out/fire/d3plot --post-modal 2 --eigout out/fire/eigout --d3eigv out/fire/d3eigv
./build/openexplicit --deck examples/m15_terzaghi_consolidation.k --db-dir out/soil --db-dt 1 --pvd out/soil/soil.pvd
ctest --test-dir build -R test_m15_multiphysics --output-on-failure
```

### M14 支座循环剪切与层合板冲击

[铅芯橡胶支座](examples/m14_lrb_rubber.k)用 Mooney–Rivlin 和 Ogden 实体描述两层橡胶，钢垫片两面同步导向。顶板预压后保持竖向位移，水平往复剪切，铅芯塑性变形产生滞回。[层合板冲击](examples/m14_cfrp_impact.k)用 150 m/s 刚性冲头撞击四边固支的碳纤维板，逐层跟踪基体与纤维破坏。

橡胶也可用于壳单元。实体支持压溃泡沫、低密度泡沫和脆性损伤。复合壳可指定 1–16 层的厚度、角度和材料。详见[材料卡、历史变量与验证范围](STRUCTURAL.md#m14-finite-strain-and-layered-shells)。

```sh
./build/openexplicit --check-deck examples/m14_lrb_rubber.k
./build/openexplicit --deck examples/m14_lrb_rubber.k --vtu bearing.vtu --json bearing.json
./build/openexplicit --deck examples/m14_cfrp_impact.k --d3plot impact/d3plot --vtu impact.vtu
ctest --test-dir build -R test_m14_hyper_foam_composite --output-on-failure
```

### M13 高速冲击与桩土相互作用

实体、壳和梁支持 Johnson–Cook（`*MAT_015`）应变硬化、速率效应、绝热升温、断裂和剥落。实体可在 `*PART` 第四列指定 EOSID，选择线性多项式、Grüneisen 或表格压实状态方程。三维岩土材料包括土与泡沫、Mohr–Coulomb、Drucker–Prager 和地质盖帽（`*MAT_005/173/193/025`）。仅使用旧材料且不指定独立 EOS 时，求解器不分配扩展历史和索引数组。

```sh
./build/openexplicit --check-deck examples/m13_taylor_jc.k
./build/openexplicit --deck examples/m13_taylor_jc.k --threads 2 --json rod.json --vtu rod.vtu
./build/openexplicit --deck examples/m13_geotech_ssi.k --threads 2 --json pile.json --vtu pile.vtu
ctest --test-dir build -R test_m13_eos_jc_geotech --output-on-failure
```

在 CPU FP64 上，190 m/s 铜杆撞击后长度为初始值的 66.0%，底部半径增至 1.61 倍，局部最高温升为 103.7 K。桩土算例先做四步隐式重力预压，再切换到显式侧向压力脉冲。见[材料卡与状态变量](STRUCTURAL.md#m13-materials-and-equations-of-state)及[回归指标和适用范围](STRUCTURAL.md#m13-verification)。

### M12 隐式分析与隐显式切换

用同一份悬臂梁网格可以先做静力和模态对照，再运行预载释放算例。第三条命令在 10 ms 时从静力平衡转入显式自由振动，结束后直接在内存里提取前两阶频率。JSON 中的 `intact_frequencies_hz` 和 `damaged_frequencies_hz` 分别记录参考状态和最终状态的频率。

```sh
./build/openexplicit --deck examples/m12_static.k --implicit-solver pcg --db-dir out/static --db-dt 0.25
./build/openexplicit --deck examples/m12_modal.k --eigout out/eigout --d3eigv out/d3eigv
./build/openexplicit --deck examples/m12_switch.k --post-modal 2 --eigout out/post/eigout \
  --d3eigv out/post/d3eigv --json out/post.json
```

[六张控制卡](STRUCTURAL.md#implicit-cards)共用 `*CONTROL_IMPLICIT_` 前缀。`GENERAL` 选择阶段，`AUTO` 控制步长，`SOLUTION` 选择 Newton 或 BFGS，`DYNAMICS` 设置 Newmark 或 HHT，`EIGENVALUE` 和 `BUCKLE` 分别请求模态和线性屈曲分析。`IMFLAG=-LCID` 使用指定曲线，`IMFLAG=2` 使用曲线 2。曲线值大于 0.5 时进入隐式阶段。

静力转显式时速度清零，动力切换保留速度。两者都保留位移、应力和材料历史。检查点 v6 可读回 v5。稀疏 LDLᵀ 分解、组装和特征值求解在 CPU 上运行。二进制振型文件以 1× 写出归一化振型，时间字段表示频率或屈曲因子。详见[算法与适用范围](STRUCTURAL.md#m12-implicit-analysis-and-phase-transfer)和 [R12 实测对照](STRUCTURAL.md#m12-verification)。

### M11 原生输出与运行控制

运行[混合冲击算例](examples/m9_impact.k)，导出动态接续包，再从当前变形、速度和材料历史开始下一阶段。

```sh
./build/openexplicit --deck examples/m9_impact.k --steps 150 \
  --d3plot out/d3plot --binout out/binout0000 --lsdyna-ascii-dir out \
  --save-restart-deck out/stage --ipc-jsonl out/status.jsonl --control-file out/control
./build/openexplicit --deck out/stage/continue_in_lsdyna.k --steps 5
```

建议使用新的输出目录。接续包沿用原始曲线，阶段时间从零开始。需保留求解时钟时请使用二进制检查点。[输出与控制手册](STRUCTURAL.md#m11-native-output-and-dynamic-restart)列出了支持的字段、控制命令和 R12 验证范围。[逐步复核](STRUCTURAL.md#m11-impact-audit)解释了第 12 例内层新暴露面没有接触力的原因，并列明第 09 例尚未解释的偏差。

### VTU、PVD 与 CSV

M9 将[混合冲击算例](examples/m9_impact.k)输出为 9 帧动画、8 张时程 CSV、终态网格和下一阶段的 `dynain` 初态。

```sh
./build/openexplicit --deck examples/m9_impact.k --pvd impact.pvd --vtu final.vtu --db-dir history --save-dynain stage1.dynain
```

在 ParaView 中打开 `impact.pvd` 即可播放。网格已经按 **1×** 写入变形坐标 `X0 + u`，再次应用 Warp By Vector 会重复叠加位移。默认读取卡片中的输出间隔，可用 `--plot-dt` 或 `--plot-every` 调整动画间隔，用 `--db-dt` 统一表格采样间隔。下一阶段将 `stage1.dynain` 与拓扑、材料、截面及新工况一起读入。详见[采样规则、数据库字段与初态传递](STRUCTURAL.md#m9-output-and-springback)。

M8 增加三维空间哈希接触、六自由度刚体碰撞、自接触、侵蚀后的表面更新和非匹配网格绑定。可运行[斜向落锤算例](examples/m8_oblique_drop.k)，查看[接口合力输出、算法范围和 R12 对照](STRUCTURAL.md#m8-general-3d-contact)。

M7 增加四边形壳、三角壳、通用截面梁、桁架、预应力索、离散弹簧和阻尼器。可直接运行[混合结构算例](examples/m7_mixed.k)和[单自由度振子](examples/m7_sdof.k)。[验证记录](STRUCTURAL.md#m7-verification)列出了加载曲线采样对反力的影响，以及 25 ms 位移与给定 R12 数据的差异。

M6 支持 MAT_024 钢材、MAT_159 混凝土、应变率效应、ConWep 爆炸荷载、面压力、初速度、多准则侵蚀和无反射边界。可从[钢筋混凝土板算例](examples/m6_rc_panel.k)开始，参阅[单位约定、R12 对照结果与验证范围](STRUCTURAL.md#m6-dynamic-materials-and-loads)。

### 1. 多核 CPU、CUDA 与 Apple Metal
- **零依赖多线程 CPU（`--threads N|auto`）**：纯标准 `C++17` 常驻线程池，单线程零同步开销，多线程下对 `Gather` 采用固定归约顺序，确保 **`1 / 2 / 4 / 8` 线程结果及跨线程断点续算 100% 逐比特全等**；对 `Atomic` 采用跨平台硬件无锁原子累加（通过 TSan / ASan / UBSan 严格并发检验）。
- **全显存驻留 CUDA GPU（`--backend cuda`）** 的纯力学显式时间积分循环（节点推进、Hex8 实体、Hughes-Liu 钢筋梁、CBIS 动量投影、三维空间哈希接触、二维分桶刚板摩擦接触、截面力监测与动态 CFL 步长归约）100% 驻留显存，消除每步 `Host ↔ Device` 往返瓶颈，并默认嵌入 PTX 以保障新架构显卡 JIT 前向兼容。热力或孔压耦合时，每步同步场变量，PCG 可调用 CUDA 稀疏矩阵乘法。
- **Apple GPU（`--backend metal`）** 通过统一内存访问节点、单元与材料历史，支持确定性 Gather 和原子散射 Atomic，可与 CPU 交换 FP32 检查点。

### 2. 大坐标单精度零吃步（`X0 + u` 参考/增量分离）
- 在米级结构（如柱顶 $y = 3.0\text{ m}$）的准静态推覆中，`FP32` 的 `1 ULP ≈ 0.238 μm` 会吞噬亚微米级单步位移增量（`~0.117 μm/step`）。OpenExplicit 将参考坐标 `X0` 与位移增量 `u` 严格分离，局部几何由 `(X0_j - X0_0) + (u_j - u_0)` 求取，步进时钟与边界插值全程保持 `FP64`，平移 `--y-offset 3.0` 后数万步 `FP32` 结果逐字节零偏差。

### 3. 工程钢筋混凝土全套非线性本构与结构耦合
- **实体单元与本构（`--material elastic|j2|kc`）**：
  - **更新拉格朗日 `Hex8`**：双线性面精确体积积分 + 4 模态 Flanagan-Belytschko 正交刚度沙漏控制 + 线性/二次体积粘性。
  - **混合硬化 J2 弹塑性（`j2`）**：对标 `*MAT_PLASTIC_KINEMATIC`，等向 + 随动混合硬化（$\beta \in [0,1]$），应力与 6 分量偏背应力客观 Jaumann 更新及纯旋率精确有限转动积分。
  - **K&C 三强度面混凝土损伤与压实 EOS（`kc`）**：对标 `*MAT_CONCRETE_DAMAGE_REL3`（默认 `40.43 MPa`，支持任意 `A0 < 0` 自动强度缩放与显式参数），含初始屈服/极限/残余三强度面、Willam-Warnke 偏平面角修正、非关联剪胀、裂缝带宽断裂能正则化（`wc`）、10 点折线体积压实 EOS、对数体积/最大主应变单元侵蚀（`*MAT_ADD_EROSION`）及 15 槽 `dynain` 初态双向接棒。
- **钢筋笼、浸入耦合与刚板摩擦接触**：
  - **6-DOF 4-IP Hughes-Liu 抗弯钢筋梁**：共旋坐标系下 4 纤维圆形截面积分（精确还原面积 $A$ 与极/抗弯惯性矩 $I_{yy}, I_{zz}, J_p$），轴向与双剪精确向后欧拉混合硬化返回映射，支持 60 字段 `*INITIAL_STRESS_BEAM` 初态背应力与端截面方向余弦导入。
  - **浸入式梁-固动量耦合（`CBIS`）**：无需共节点网格即可将纵筋与箍筋笼质量加权动量无损耦合进混凝土六面体，宿主混凝土侵蚀删除瞬间自动永久解绑（绝不误重绑邻近单元）。
  - **`RZ` 铰支刚性加载板双向摩擦接触与全局控制**：支持偏心压弯自由倾转（或锁转）的有限尺寸刚性板、二维分桶 + 高度包围盒剔除的 `SOFT=1` 双向罚函数库仑摩擦接触（侵蚀后自动暴露内层新表面）、时变全局质量阻尼、物理重力场、选择性临界步长质量缩放（`DT2MS`）及多截面混凝土/钢筋轴力监测面。

### 4. 开放 `.k` / `dynain` 流式导入与 `1×` 真实尺度 VTK 导出
- **单遍流式 `.k` / `dynain` 读取器（`--deck`）**：同时兼容自由逗号格式与无分隔符紧贴定宽格式（`10I8` / `I8+3F16` / `8F10` / `5F16`），自动分区可变形混凝土实体、多截面钢筋梁（正确分离第 3 方向参考节点 `N3`）与刚性加载板网格，单遍完成百万级单元及爆后残余应力场装载。
- **`1×` 真实物理尺度 VTK 导出（`--vtk`）**：输出可直接用 ParaView / VisIt 打开的 `.vtk` 非结构网格（`VTK_HEXAHEDRON` + `VTK_LINE`），**严格输出真实变形坐标 `X0 + 1.0 * u`（绝不默认夸大变形）**，附带节点位移/速度矢量及单元 `part_id`、`alive`、静水压力、von Mises 等效应力与损伤/等效塑性应变场。

---

## M10 跨领域盲测的 12 例实测对照

[昆山超算 16 核 LS-DYNA R12.1-190 参考数据](tests/data/scnet_r12_12cases.json)与 OpenExplicit v1.0.0 四线程 CPU（AppleClang Release）及 NVIDIA RTX 4080 CUDA（NVCC 12.1 `sm_89` / MSVC 14.38 Release）真机实测对照。逐例运行原始输入卡，采用 Gather 组装和卡片指定的数据库间隔。ME 为同一时刻动能 KE 与内能之和，IE 为终态内能。

| 编号 | 工况 | 观测量 | SCNet R12 | CPU FP64 | CUDA FP64 | CUDA FP32 |
|---|---|---|---:|---:|---:|---:|
| 01 | 弹性波吸收边界 | ME peak → end (J) | 0.252784 → 0.009884 | 0.253360 → 0.019358 | 0.253360 → 0.019358 | 0.253360 → 0.019358 |
| 02 | 循环 J2，八点 Hex8 | Fy min / max (kN), IE (J) | −518.35 / +530.89, 4288.66 | −518.36 / +531.04, 4288.71 | −518.36 / +531.04, 4288.71 | −518.36 / +531.04, 4288.71 |
| 03 | 抗锁定悬臂，Tet4 公式 13 | Fx end (kN), IE (J) | −48.057, 454.59 | −48.176, 454.58 | −48.176, 454.58 | −48.176, 454.58 |
| 04 | L 形组合刚体 | KE end (J) | 18.6361 | 18.3167 | 18.3167 | 18.3167 |
| 05 | 钢板，ConWep 地爆 | uz min (mm), Fz peak (kN), IE (kJ) | −66.37, 4055.0, 64.34 | −65.87, 3660.4, 61.47 | −65.87, 3660.4, 61.47 | −65.87, 3660.4, 61.47 |
| 06 | 钢筋混凝土柱，ConWep 空爆 | uz min (mm), Fz peak (kN), IE (J) | −5.316, 952.47, 1401.2 | −4.612, 1036.05, 1354.4 | −4.664, 1036.05, 1352.5 | −4.530, 1036.05, 1358.0 |
| 07 | 偏心爆坑柱推覆 | P peak (kN), θz (rad), rebar (kN) | 771.52, −0.01354, 337.5 | 830.80, −0.01108, 329.44 | 830.80, −0.01108, 329.44 | 830.84, −0.01110, 329.63 |
| 08 | 预应力箱梁 | Fz end (kN), IE (J), T₅₀₀₁ / T₅₀₀₂ (kN) | 317.23, 2355.0, 74.65 / 71.80 | 329.32, 2412.8, 76.40 / 75.81 | 329.32, 2412.8, 76.40 / 75.81 | 329.32, 2412.8, 76.40 / 75.81 |
| 09 | 钢筋混凝土梁落锤 | uz min (mm), vz end (m/s), Fz peak (kN) | −9.029, +1.189, 653.96 | −6.615, +1.048, 526.28 | −6.639, +0.987, 526.28 | −6.634, +1.149, 526.28 |
| 10 | 钢管压溃与初态导出 | Fz peak (kN), IE (J), IE / 24 mm (kN) | 389.22, 5049.9, 210.41 | 362.21, 5267.0, 219.46 | 361.02, 4726.5, 196.94 | 362.08, 4581.4, 190.89 |
| 11 | 隔震门架 | KE initial (J), ux₁ max (mm), Fx peak (kN) | 3783.66, 45.248, 136.71 | 3783.66, 45.319, 136.67 | 3783.66, 45.319, 136.67 | 3783.66, 45.319, 136.67 |
| 12 | 弹体与侵蚀板 | KE peak → end (J) | 2219.8 → 819.96 | 2119.5 → 143.89 | 2119.5 → 143.89 | 2119.5 → 143.79 |

07 的钢筋力参考值取自随附的验证说明。11 的 `ux_end_mm=0` 来自转角表，已剔除。40 ms 时节点 1、17 的平移参考值约为 41、43 mm，CPU 与 CUDA 双/单精度实测均为 41.25、43.02 mm。12 的 R12 起列值是峰值，OpenExplicit 初始值与峰值均为 2119.5 J。全套 15 项 CTest（含 `test_m10_v1_validation` 的 48 条 CPU/CUDA `FP64+FP32` 轨迹）在 RTX 4080 真机全部通过（`test_m10_v1_validation` 耗时 `118.88 s`）。

**结果边界**　09 落锤在 CPU 与 CUDA 均可靠回弹且主冲击峰值接触力一致至 10 位有效数字（`526.277 kN`），但跨中挠度幅值低于 R12 约 27%，且受后期 CSCM 软化碎裂微震影响，不同数学库（Apple `libm` / MSVC `ucrt` / CUDA `libdevice`）的残余回弹速度分布在 `+0.99`–`+1.50 m/s`（对应速度反转量 `Δv = 6.99–7.50 m/s`）。10 薄壁压溃屈曲对浮点舍入敏感，CPU `FP64`（macOS `5267.0 J` / Windows `4703.7 J`）、CUDA `FP64`（`4726.5 J`）与 `FP32`（`4581.4 J`）间存在分支差异。12 各后端均删除 8 个单元、暴露 20 个内表面，未记录到新暴露面受力，动能下降不能证明内层再次接触减速。

第 01 例吸收 92.36% 的机械能，R12 为 96.09%。第 04 例自由旋转时动能相对极差为 5.43 × 10⁻¹⁵。第 08 例四根钢束的初拉力均为 50 kN，终态增量均超过 15 kN。第 10 例回读了变形节点和 768 条壳应力记录。

### 复现实测

按下方步骤构建时，CMake 如找到 Python 3 会自动生成 `build/v1_matrix`。也可单独运行生成器。无 Python 时，M10 只运行第 04 例的 C++ 刚体子集。CUDA 构建检测到设备时，会在两种精度下分别对比同精度 CPU 与 R12。详见[取值方法、容差与验证范围](STRUCTURAL.md#m10-validation-matrix)。

```sh
python3 tools/gen_v1_validation_matrix.py --out-dir decks
./build/openexplicit --check-deck decks/case10_steel_tube_crush_dynain.k
./build/openexplicit --deck decks/case10_steel_tube_crush_dynain.k --threads 4 --backend cpu --prec fp64 --db-dir tube_db --save-dynain tube.dynain
ctest --test-dir build -C Release -R test_m10_v1_validation -V
```

## 精度对账与真机性能实测

### 1. 材料与构件多级四方对账（OpenExplicit CPU / CUDA vs 解析解 / LS-DYNA R12）

#### (a) 连续体与 K&C 混凝土本构对账

| 验证层级与工况 | LS-DYNA R12 基准 | OpenExplicit (CPU / CUDA) | 相对偏差 |
| :--- | :---: | :---: | :---: |
| **M1 线弹性直杆轴压**（`5,000` Hex8，$\delta=1\text{ mm}$） | `1201.081 kN` (`IE = 600.376 J`) | **`1201.082 kN`** (`600.376 J`) | **`0.00006%`** |
| **M2 J2 混合硬化直杆**（`5,000` Hex8，$\delta=2\text{ mm},\,\beta=0.5$） | `961.602 kN` ($\Delta b = 0.152215\text{ mm}$) | **`961.644 kN`** (`0.152217 mm`) | **`0.0042%`** |
| **M3a K&C 单轴压缩软化**（`10 mm` 立方，$-0.6\%$ 应变） | 峰值 `-40.349 MPa` · 损伤 $\delta=1.8559$ | **`-40.455 MPa`** · $\delta=$ **`1.8536`** | **`0.26%` / `0.12%`** |
| **M3a K&C 单轴拉伸断裂**（`10 mm` 立方，$+0.25\%$ 应变） | 抗拉峰值 `+3.528 MPa` → 残余 `0.000` | **`+3.543 MPa`** → **`0.000 MPa`** | **`0.42%`** |
| **M3a K&C 静水压实 EOS**（体积应变 $e_v = -0.09494$） | `567.282 MPa` | **`567.248 MPa`**（卸载 $K_u = 30.83\text{ GPa}$） | **`0.006%`** |
| **M3a K&C 10 MPa 围压三轴压缩**（$-1.0\%$ 轴向应变） | `-94.627 MPa` | **`-94.715 MPa`** | **`0.093%`** |
| **M3b $\phi 16$ 悬臂钢筋大挠度塑性弯曲**（$L=0.20\text{ m},\,+15\text{ mm}$） | 根部弯矩 `354.90 N·m` · 剪力 `1807.1 N` | **`355.11 N·m`** · **`1839.5 N`** | **`0.06%` / `1.79%`** |
| **M3b CBIS 钢筋混凝土复合轴向刚度**（理论 `400.85 MN/m`） | — | **`399.86 – 402.66 MN/m`** | **`≤ 0.46%`** |

#### (b) M3d 三种损伤工况的残余承载力

以下为 M3d 发布时的 CPU、GPU 与 R12 实测存档。v1.0.0 修正了 CBIS 对协调运动的耗散。[新版三组 CPU 实测](STRUCTURAL.md#m3d-residual-capacity)与上方第 07 例分别使用默认积分步和数据库对齐步。两者的峰值分别为 830.68、830.80 kN。第 07 例的 R12 参考值取自昆山超算这批结果。

构件规格：`0.16 × 0.48 × 0.16 m` K&C `40.43 MPa` 混凝土柱 + 4 根 $\phi 16$ 纵筋 + 5 道 $\phi 8$ 箍筋笼（`CBIS` 耦合）+ 顶部 `RZ` 自由偏心刚性压板（`SOFT=1, μ=0.3`），平滑下压 `4.0 mm`（`15 ms`，`tools/gen_m3d_rc_column_deck.py` 生成同一 `.k` 输入卡）。

| 损伤预设工况 | 求解器与后端 | 峰值残余承载力 $P_{\text{peak}}$ (kN) | 相对完好柱退化率 | 中截面钢筋轴力 (kN) | 中截面钢筋分担率 | 压板偏心转角 $\theta_z$ (rad) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **`intact`**<br/>（完好 RC 柱） | LS-DYNA R12 | `1589.88` | `0.0%` | `341.26` | `32.4%` | `+0.00003` (`≈ 0`) |
| | **OpenExplicit CPU FP64 (4T)** | **`1652.75`** | **`0.0%`** | **`338.88`** *(差 0.70%)* | `25.3%` | **`0.00000`** |
| | **OpenExplicit CUDA FP32** | **`1652.74`** | **`0.0%`** | **`338.88`** | `25.3%` | **`0.00000`** |
| **`pre_damaged`**<br/>（偏心 `+X` 爆损初态<br/>$\lambda_0 = 3.5\times 10^{-4}$） | LS-DYNA R12 | `1442.44` | `-9.27%` | `341.48` | `36.5%` | `-0.00498` |
| | **OpenExplicit CPU FP64 (4T)** | **`1536.41`** | **`-7.04%`** | **`339.51`** *(差 0.58%)* | `28.8%` | **`-0.00273`** |
| | **OpenExplicit CUDA FP32** | **`1536.42`** | **`-7.04%`** | **`339.51`** | `28.8%` | **`-0.00273`** |
| **`crater`**<br/>（偏心 `+X` 侧向爆坑<br/>混凝土剥落露筋） | LS-DYNA R12 | `769.50` | `-51.60%` | `337.51` | `62.8%` | `-0.01348` |
| | **OpenExplicit CPU FP64 (4T)** | **`856.98`** | **`-48.15%`** | **`329.63`** *(差 2.34%)* | **`49.0%`** | **`-0.01116`** |
| | **OpenExplicit CUDA FP32** | **`857.03`** | **`-48.15%`** | **`329.66`** | **`49.0%`** | **`-0.01115`** |

---

### 2. 真机性能实测：从百万单元级爆后桥墩（RTX 4080 180W）到轻薄本多核 CPU

v1.0.0 本地实测使用 AppleClang 21、macOS arm64、Release 与 4 线程 CPU。12 例双精度与单精度共 24 次完整计算，最终一轮 CTest 用时 **19.11 s**。另用 40,000 个 Hex8 的 K&C 直杆做三次 500 步 FP64 Gather 测试。积分耗时中位数为 **2.145 s**，即 **107.26 ns/单元步**，三次耗时范围为 2.088–2.624 s。

```sh
./build/openexplicit --mesh custom --nx 20 --ny 100 --nz 20 --material kc --steps 500 --prec fp64 --assembly gather --backend cpu --threads 4
```

以下 RTX 4080 和 Apple M5 数据为此前版本的实测记录。桥墩仅报告实际运行的 2,000 步。

#### (a) GPU 端到端吞吐与百万单元实产模型实测（NVIDIA RTX 4080 16 GB，锁功耗墙 180 W）

| 模型规模与物理复杂度 | 单元总数 | 运行配置 | 步数 | 纯积分耗时 | 单单元步耗时 (`ns/elem-cycle`) | **求解器显存占用** | 工程意义与对比 |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: | :--- |
| **`Mesh-L` 线弹性直杆** | `625,000` Hex8 | CUDA `FP32 Atomic` | `23,305` | `7.73 s` (总 `8.10 s`) | **`0.530`** (`1.89 Gz/s`) | **`135.0 MB`** | 较 6 核 R12 步速快 **`252×`** |
| **`Mesh-L` J2 混合硬化弹塑性** | `625,000` Hex8 | CUDA `FP32 Atomic` | `23,317` | `9.30 s` (总 `9.59 s`) | **`0.638`** (`1.57 Gz/s`) | **`152.5 MB`** | 完整 20 ms 弹塑性 `< 10 s` |
| **`Mesh-L` K&C 三面损伤混凝土** | `625,000` Hex8 | CUDA `FP32 Atomic` | `2,000` / `12,000` | `3.78 s` / `54.34 s` | **`3.03`** (峰前) / **`7.25`** (软化) | **`153.1 MB`** | 含 `FP64` 三面+EOS 精确返回映射 |
| **实产爆后全模桥墩 `MirrorFull`**<br/>（`589 MB` 原生 `.k` + `dynain` 初态） | **`1,195,448`**<br/>(`1.178M` K&C 实体 +<br/>`17.8k` 钢筋梁 + `53.4k` CBIS) | **CUDA `FP32 Atomic`** | `2,000` | `20.16 s` | `8.431` | `835.8 MB` | 另计输入解析 13.05 s |

#### (b) 无独显轻薄本多核 CPU 扩展性实测（Apple Silicon M5 笔记本，`40,000` K&C 混凝土单元，`FP64 Gather`）

| CPU 线程数 (`--threads`) | 500 步纯积分耗时 (s) | 单区步耗时 (`ns/zone-cycle`) | 加速比 | 与单线程结果差异 |
| :---: | :---: | :---: | :---: | :---: |
| `1` | `4.653` | `232.63` | `1.00×` | 基准 |
| `2` | `2.458` | `122.91` | `1.89×` | **`0.0` (bit-exact)** |
| `4` | `1.414` | `70.71` | `3.29×` | **`0.0` (bit-exact)** |
| `8` | `1.053` | **`52.65`** | **`4.42×`** | **`0.0` (bit-exact)** |

---

## 快速开始

### 环境要求
- **必选**：`CMake >= 3.24` + 任意支持 `C++17` 的编译器（GCC 9+ / Clang 11+ / AppleClang / MSVC 2019+）
- **可选**　`CUDA Toolkit >= 11.8` 用于启用 NVIDIA GPU 后端。
- **可选**：`Python >= 3.8`（仅用于运行 `tools/` 下生成对照 `.k` 输入卡的辅助脚本）

### 1. 纯多核 CPU 编译与自检（Linux / macOS / Windows 通用，无需显卡）

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DOPENEXPLICIT_ENABLE_CUDA=OFF -DOPENEXPLICIT_ENABLE_METAL=OFF
cmake --build build --config Release --parallel 4
ctest --test-dir build -C Release --output-on-failure -V
```

### 2. 启用 CUDA GPU 后端编译与自检（Linux / Windows）

```bash
# 默认自动识别本机 NVIDIA 显卡架构 (native)，也可显式指定（如 -DCMAKE_CUDA_ARCHITECTURES=89 嵌入 PTX）
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DOPENEXPLICIT_ENABLE_CUDA=ON
cmake --build build --config Release --parallel 4
ctest --test-dir build -C Release --output-on-failure -V
```

Windows 用户可在仓库根目录直接运行 `check.cmd`：脚本自动探测 Visual Studio Build Tools 与 CUDA（未装 CUDA 自动回退纯 CPU 编译），并完整执行 `CTest` 验收套件。

---

## 命令行使用示例

### 1. 受损钢筋混凝土柱推覆、外部 `.k` 输入卡与 `1×` 真实尺度 VTK 导出

```bash
# 直接运行内置侧向爆坑 RC 柱推覆（自动调用全部 CPU 核心），导出 1x 真实变形 VTK 与时程 CSV
./build/openexplicit --rc-column crater --threads auto --vtk crater_1x.vtk --csv crater.csv --json crater.json

# 生成含梁和接触的钢筋混凝土柱输入卡，用 CUDA 或多核 CPU 求解
python3 tools/gen_m3d_rc_column_deck.py --preset pre_damaged --out rc_predamaged.k
./build/openexplicit --check-deck rc_predamaged.k --json compatibility.json
./build/openexplicit --deck rc_predamaged.k --backend auto --prec fp32 --assembly atomic --vtk predamaged_1x.vtk

# 在 CUDA 上读取含百万单元与 dynain 初态的工程 .k 模型，并在中途存盘续算
./build/openexplicit --deck main.k --backend cuda --prec fp32 --assembly atomic --steps 50000 --save-ckpt pier_50k.bin
./build/openexplicit --deck main.k --backend cuda --prec fp32 --assembly atomic --load-ckpt pier_50k.bin --vtk pier_final.vtk
```

### 2. 连续体直杆基准（线弹性 / J2 混合硬化 / K&C 混凝土）

```bash
# 多线程纯 CPU 运行 K&C 40.43 MPa 混凝土软化基准，并导出 15 槽 ASCII dynain 初态文件
./build/openexplicit --mesh s --threads 4 --material kc --delta 0.0025 --tend 0.020 --save-dynain kc_state.dynain

# 在 GPU 上运行 625,000 单元三维 J2 混合硬化弹塑性算例
./build/openexplicit --mesh l --backend gpu --prec fp32 --assembly atomic \
  --material j2 --sigy 2e7 --etan 3e9 --beta 0.5 --delta 0.002 --tend 0.020
```

### 主要 CLI 参数速查

| 参数 | 默认值 | 说明 |
| :--- | :--- | :--- |
| `--backend cpu\|gpu\|cuda\|metal\|auto` | `cpu` | `gpu` 优先选择 CUDA，其次 Metal。`auto` 允许回退到多线程 CPU |
| `--implicit-solver auto\|ldl\|pcg` | `auto` | 自动选择或指定隐式平衡方程的线性求解器 |
| `--eigout PATH` | `eigout` | 写出特征值、参与因子及同名 CSV |
| `--d3eigv PATH` | `d3eigv` | 写出二进制振型文件族 |
| `--post-modal N` | 关闭 | 时间积分结束后比较参考与最终状态的前 N 阶频率 |
| `--threads auto` 或 `--threads N` | `1` | 设置 CPU 线程数，`0` 或 `auto` 使用硬件并发线程数 |
| `--detect-hardware [--json]` | 空 | 查看逻辑处理器、内存、驱动、插件状态和 GPU 列表 |
| `--peek-lines FILE:LINE[:RADIUS]` | 半径 3 | 以 JSON 输出从 1 起计的源文件行号与上下文 |
| `--check-deck FILE` | 空 | 检查包含文件、参数、关键词和单元公式，遇到不支持的物理卡返回 2。`--json` 输出到标准输出，`--json PATH` 写入文件 |
| `--deck FILE` | 空 | 读取并求解 LS-DYNA、Abaqus 或带配置的 Gmsh 模型 |
| `--mesh-quality FILE` | 空 | 求解前检查网格，可加 `--json [PATH]` 和 `--export-initial-vtu OUT.vtu` |
| `--gmsh-config [FILE.json]` | 空 | 单独给出该选项时读取同目录的 `<stem>.oe.json`，省略选项时不查找配置 |
| `--rc-column PRESET` | 空 | 内置参数化 RC 柱推覆工况：`intact`（完好）、`pre_damaged`（偏心预损）或 `crater`（侧向爆坑） |
| `--d3plot PATH` | 空 | 原始网格与真实变形分卷，和 PVD 共用动画间隔 |
| `--d3plot-prec sp\|dp`、`--d3plot-max-mb N` | `sp`、1024 | 四或八字节字长，按 MiB 分卷，单帧不拆分 |
| `--binout PATH`、`--lsdyna-ascii-dir DIR` | 空 | LSDA 二进制库、结构 ASCII 时程、热分析 `thout` 与 `d3hsp`，与 CSV 共用各表采样间隔 |
| `--save-restart-deck DIR` | 空 | 配合 `--deck` 导出中途状态与下一阶段输入卡 |
| `--ipc-jsonl PATH`、`--control-file PATH` | 空 | 逐行推送状态（`-` 输出到 stderr），接受 `pause`、`resume`、`sw1`、`sw2`、`sw3` 和 `stop` |
| `--vtu PATH.vtu` | 空 | 终态二进制 VTK XML，保留混合拓扑、刚体、外部单元号与侵蚀标记 |
| `--pvd PATH.pvd` | 空 | 时间序列索引与同级 `PATH_frames/frame_00000.vtu` 等帧文件 |
| `--plot-dt S` 或 `--plot-every N` | 卡片或采样间隔 | 按秒或步数指定动画间隔，覆盖 `*DATABASE_BINARY_D3PLOT` |
| `--db-dir DIR` | 空 | 输出八张结构时程及启用的温度、孔压 CSV，使用各自的 `*DATABASE_*` 时间间隔 |
| `--db-dt S` | 空 | 统一各表的时间间隔，优先于显式 `--sample-every N` 和卡片 |
| `--vtk PATH.vtk` | 空 | 导出终态实体（`VTK_HEXAHEDRON`）与钢筋梁（`VTK_LINE`）非结构网格，严格固定 **`1×` 真实变形尺度** |
| `--mesh s\|l\|custom` | `s` | 结构化直杆网格 `s` (`10×50×10`)、`l` (`50×250×50`) 或 `custom`（配合 `--nx --ny --nz`） |
| `--prec fp32\|fp64` | CPU/CUDA 为 `fp64`，Metal 为 `fp32` | Metal 只支持 FP32 场变量，使用主机双精度时钟与补偿能量累加 |
| `--assembly gather\|atomic` | `gather` | `gather` 为确定性 CSR 汇聚；`atomic` 为高吞吐无锁/设备原子散射 |
| `--material elastic\|j2\|kc` | `elastic` | 线弹性、混合硬化 J2 弹塑性或 K&C `40.43 MPa` 三强度面损伤混凝土 + 压实 EOS |
| `--voleps --mxeps --no-erosion` | `1.5 0.8 0` | K&C 混凝土对数体积应变、最大主应变侵蚀阈值与侵蚀开关 |
| `--save-ckpt FILE` 或 `--load-ckpt FILE` | 空 | 保存或恢复同一模型、同一精度的二进制快照，保留时间、速度和接触历史 |
| `--save-dynain PATH` | 空 | 导出变形节点及材料历史。`*INTERFACE_SPRINGBACK_LSDYNA` 默认写入工作目录的 `dynain` |
| `--load-dynain PATH` | 空 | 内置 K&C 直杆初态覆盖。结构模型使用 `*INCLUDE` 导入 |
| `--csv --json --sample-every` | 空 | 输出采样时程 CSV 与完整运行统计 JSON（所有物理量严格采用国际单位制 SI） |

---

## 仓库目录结构

```text
OpenExplicit/
├── desktop/                         # Tauri v2 宿主、React 工作站、VTU 预览及桌面测试
├── CMakeLists.txt                   # 跨平台构建入口（自动探测 CUDA / Threads / Python3，支持零依赖纯 CPU）
├── check.cmd                        # Windows 一键编译与 CTest 验收脚本（自动适配 VS / CUDA / 纯 CPU）
├── check.cu                         # CUDA 设备与核函数启动冒烟自检
├── STRUCTURAL.md                    # 耦合结构求解器 C++ API、物理约定与 .k 卡片支持规范
├── apps/
│   └── fhy_gpufem_bench.cpp         # openexplicit 命令行驱动（直杆 / RC 柱 / .k 读取 / VTK / 断点调度）
├── src/
│   ├── common/                      # CPU 与 CUDA 100% 共用的同源物理与数据结构头文件
│   │   ├── types.hpp                # 基础向量运算与运行模式枚举 (namespace openexplicit = fhy)
│   │   ├── mesh.hpp                 # X0+u 分离网格、静定边界与 Node-to-Corner CSR 构建
│   │   ├── solver_config.hpp        # 物理参数校验、五次平滑加载与 FP64 步进时钟
│   │   ├── hex8.hpp                 # 双线性面精确体积单点 Hex8、应变率、4 模态刚度沙漏与粘性
│   │   ├── mixed_solid.hpp          # 多积分点 Hex8(ELFORM=2)、Wedge6(ELFORM=15) 与 Tet4(ELFORM=10/13)
│   │   ├── nodal_pressure.hpp       # 按材料隔离的节点压力平均抗体积锁定四面体投影 (ELFORM=13)
│   │   ├── rigid_body.hpp           # 能量/空间角动量精确守恒的 6-DOF 四元数多刚体与 CNRB 内核
│   │   ├── j2.hpp                   # Jaumann 客观旋率、纯旋率精确有限转动与混合硬化 J2 径向返回
│   │   ├── material_dispatch.hpp    # 实体强度、独立 EOS 与失效判定
│   │   ├── history_pool.hpp         # 积分点扩展历史按列紧凑存储
│   │   ├── eos.hpp                  # 线性多项式、Grüneisen 与表格压实
│   │   ├── johnson_cook.hpp         # 实体、壳、梁 J-C 塑性和断裂
│   │   ├── geotech.hpp              # 四种土体返回映射
│   │   ├── kc_concrete.hpp          # K&C 三强度面混凝土损伤、Willam-Warnke、10 点压实 EOS 与侵蚀
│   │   ├── dynain_io.hpp            # 变形节点、实体、梁与壳的 dynain 初态读写
│   │   ├── beam_hl.hpp              # 6-DOF 4-IP 圆形截面 Hughes-Liu 抗弯钢筋梁与梁初态导入
│   │   ├── cbis.hpp                 # 浸入式梁-固 (Beam-in-Solid) 动量耦合与宿主侵蚀自动解绑
│   │   ├── contact_3d.hpp           # 三维空间哈希接触、侵蚀边界、绑定和合力归约
│   │   ├── rigid_contact.hpp        # 二维分桶 + 高度剔除 RZ 铰支刚板双向罚函数库仑摩擦接触
│   │   ├── rc_column.hpp            # 参数化完好 / 预损 / 侧向爆坑钢筋混凝土柱模型生成器
│   │   ├── checkpoint.hpp           # 连续体二进制无损快照 (64-bit FNV-1a 校验)
│   │   └── structural_*.hpp         # 耦合结构模型、原子原语、分阶段核函数视图与耦合二进制快照
│   ├── io/
│   │   ├── k_preprocessor.hpp       # 递归 *INCLUDE、参数表达式引擎与 Fail-Closed 兼容性预检
│   │   ├── k_reader.hpp             # 单遍流式自由/紧贴定宽 LS-DYNA .k + dynain 解析器
│   │   ├── database_writer.hpp      # 八张 CSV 时程数据库与共享采样
│   │   ├── d3plot_*.hpp             # 四字节与八字节分卷读写
│   │   ├── binout_writer.hpp        # LSDA 读写
│   │   ├── lsdyna_*.hpp             # 原生时程字段与 ASCII 输出
│   │   ├── runtime_control.hpp      # JSONL 与控制文件
│   │   ├── output_writer.hpp        # 直杆与耦合结构采样输出
│   │   ├── vtu_writer.hpp           # 二进制 VTU 与 PVD 动画
│   │   └── vtk_writer.hpp           # 严格 1x 真实物理变形尺度混合拓扑 VTK 非结构网格导出器
│   ├── multiphysics/                # 实体热传导、塑性生热、Biot 孔压与排水
│   ├── implicit/                    # 稀疏求解、切线装配、隐式积分、特征值与阶段切换
│   ├── cpu/                         # 纯 C++17 常驻线程池与多线程显式求解器
│   └── gpu/                         # CUDA 显式求解与隐式 PCG、Metal 显式求解和内嵌着色器
├── tests/                           # CTest 自动化物理、耦合、多线程与 I/O 验收套件
└── tools/                           # 独立验证辅助脚本（生成同网格 LS-DYNA R12 对照 .k 输入卡）
    ├── gen_m1_lsdyna_deck.py
    ├── gen_m2_lsdyna_deck.py
    ├── gen_m3d_rc_column_deck.py
    └── gen_v1_validation_matrix.py
```

---

## 演进路线图（Roadmap）

完整技术进展见 [ROADMAP.md](ROADMAP.md)：

- [x] **M0** 用 [CUDA 冒烟测试](check.cu)检查编译和设备执行。
- [x] **M1 · 线弹性显式内核与双后端地基**：更新拉格朗日 Hex8、精确体积刚度沙漏、`X0 + u` 防单精度吃步、`CPU / CUDA` × `Gather / Atomic` 四方对账。
- [x] **M2 · 非线性历史状态与无损断点续算**：混合硬化 J2 弹塑性、客观 Jaumann 率与背应力张量、逐比特无损二进制 Checkpoint/Restart。
- [x] **M3 · 钢筋混凝土非线性损伤、梁固耦合与百万单元结构推覆**：K&C 三强度面混凝土 + 压实 EOS + 侵蚀 + 15 槽 `dynain`、6-DOF 4-IP Hughes-Liu 钢筋梁 + `CBIS` 浸入动量耦合、`RZ` 自由刚性加载板双向摩擦接触、三工况受损 RC 柱与 `120 万` 单元实产爆后桥墩 GPU 验证。
- [x] **M4 · 开放网格生态与多核 CPU 算力普惠**：零依赖 `C++17` 多线程 CPU 后端（跨线程 `0.0` bit-exact）、单遍流式 `.k` / `dynain` 非结构网格读取器与严格 `1×` 真实变形尺度 VTK 场导出。
- [x] **M5** 支持[输入检查](STRUCTURAL.md#m5-input-and-compatibility)、分部件材料、混合 Hex8 / Wedge6 / Tet4、选择性体载荷、空间截面与六自由度多刚体。参见[重建算例与对照限制](STRUCTURAL.md#m5-regression-cases)。
- [x] **M6–M8** 支持率相关材料、爆炸冲击、壳与梁索、离散单元和三维接触。
- [x] **M9** 支持二进制 VTU/PVD、八张时程数据库与实体、梁、壳的双向 `dynain` 初态传递。
- [x] **M10 / v1.0.0** 增加 12 例跨领域 R12 盲测、关键字手册与 CPU / CUDA 自动对比。
- [x] **M11 / v1.1.0** 增加 LS-DYNA 原生数据库、动态接续包、运行控制与第 09、12 例复核。
- [x] **M12 / v1.3.0** 增加隐式静动力、模态与屈曲分析、隐显式内存切换及损伤后频率对比。
- [x] **M13 / v1.5.0** 增加 Johnson–Cook、三种独立 EOS、四种岩土材料及按需分配的扩展历史。
- [x] **M14 / v1.7.0** 支持有限变形橡胶、两种泡沫、分层复合壳和脆性损伤。
- [x] **M15 / v1.9.0** 支持实体热力双向耦合、饱和土有效应力、孔压消散与场变量续算。
- [x] **M16 / v2.0.0** 增加可选 CUDA 插件、桌面工作站、硬件探测、内存估算和三平台发布流程。
- [x] **M17 / v2.1.0** 增加 [Apple Silicon Metal](STRUCTURAL.md#m17-apple-silicon-metal) 显式 Hex8 求解和桌面 Apple GPU 选项。
- [x] **M18 / v2.2.0** 增加 [Abaqus、Gmsh 读卡和 CFL 体检](STRUCTURAL.md#m18-mesh-import-and-cfl-diagnostics)。
- [x] **M19 / v2.3.0** 增加[弧长法与多步长子循环](STRUCTURAL.md#m19-arc-length-and-subcycling)。
- [x] **M20 / v2.5.0** 增加[结果回放、曲线对账、DOE 与 Python SDK](STRUCTURAL.md#m20-post-processing-and-automation)。
- [x] **M21 / v2.6.0** 新增[五组 R12 回归和 Metal 混合实体、CSCM 与面载荷](STRUCTURAL.md#m21-r12-regression-and-metal-v2)。
- [x] **M22 / v2.8.0** 增加[Abaqus 两步分析、Rayleigh 阻尼、SRSS/CQC、FRF 和 CUDA 子循环](STRUCTURAL.md#m22-preload-damping-and-frequency-response)。
- [x] **M23 / v3.0.0** 增加[WebGL2 视口、XYZ 剖切、透明 PNG 与六类参数化模板](STRUCTURAL.md#m23-engineering-workstation)。

---

## 开源协议与参与贡献

本项目采用 **[MIT License](LICENSE)** 开源——你可以自由地在个人笔记本、实验室工作站、云服务器或商业工程项目中编译、修改和集成 OpenExplicit，无需担心任何软件许可证锁死你的算力。欢迎阅读 [CONTRIBUTING.md](CONTRIBUTING.md) 并提交 Issue 或 Pull Request！
