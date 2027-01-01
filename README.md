<div align="center">

# OpenExplicit

**零外部依赖的开源隐式 / 显式 / 多物理场 / 抗震有限元求解器与工程工作站**<br/>
**不受特定商业软件与 License 束缚——无论手头是 NVIDIA 显卡、Apple Silicon 芯片还是多核 CPU，都能直接完成高保真非线性结构计算**

[English](README.en.md) · [直接下载 v3.0.0](https://github.com/fhy12130-afk/OpenExplicit/releases/tag/v3.0.0) · [桌面工作站指南](desktop/README.md) · [Python SDK](python/README.md) · [求解器与卡片规范](STRUCTURAL.md) · [演进路线图](ROADMAP.md) · [更新日志](CHANGELOG.md)

[![License: MIT](https://img.shields.io/badge/License-MIT-crimson.svg)](LICENSE)
[![Release](https://img.shields.io/badge/Release-v3.0.0-0ea5e9)](https://github.com/fhy12130-afk/OpenExplicit/releases/tag/v3.0.0)
![Standard](https://img.shields.io/badge/Standard-C%2B%2B17%20%7C%20CUDA%2017%20%7C%20Metal-2563eb)
![Zero Dependencies](https://img.shields.io/badge/Dependencies-Zero-059669)
![Platforms](https://img.shields.io/badge/Platforms-Windows%20%7C%20macOS%20%7C%20Linux-7c3aed)
[![CI](https://github.com/fhy12130-afk/OpenExplicit/actions/workflows/ci.yml/badge.svg)](https://github.com/fhy12130-afk/OpenExplicit/actions/workflows/ci.yml)

</div>

---

## 一、核心定位与全景能力（v3.0.0）

**OpenExplicit** 是一个从底层自主研发、核心求解器零第三方库依赖的跨平台计算力学平台（已完成 [M0–M23 全 24 个里程碑](ROADMAP.md)）。它围绕工程结构、冲击爆炸、抗震反应谱、岩土与热-力耦合等场景设计，提供 **原生 C++17 / CUDA 17 / Metal 内核**、**Tauri v2 跨平台桌面工程工作站（OpenExplicit Desktop v3.0）** 与 **零依赖 Python SDK（`pyopenexplicit`）**。

| 维度 | OpenExplicit v3.0.0 已落地能力 |
|---|---|
| **计算后端** | **多核 CPU**（零依赖 C++17 线程池，Gather 跨线程 `0.0` 逐比特一致）· **NVIDIA CUDA GPU**（全显存驻留显式/接触/多物理场/多速率子循环 + 隐式 PCG + 动态插件 `openexplicit_cuda.{dll,so}`）· **Apple Silicon Metal GPU v2**（原生零拷贝统一内存 FP32，支持混合实体/CSCM/ConWep/NRBC，无需安装第三方 GPU SDK） |
| **输入格式** | **LS-DYNA**（`.k`/`.key`/`.dyn` + `dynain`，递归 `*INCLUDE`、`*PARAMETER_EXPRESSION`、失败封闭 `--check-deck` 预检）· **Abaqus**（`.inp` 单步/两步链式、装配实例、超弹、接触、热力、Riks）· **Gmsh**（ASCII v2.2/v4.1 `.msh` + [JSON 配置](GMSH.md)） |
| **分析类型** | 显式动力学（含 CPU/CUDA **2×–16× 多速率 CFL 子循环**）· 隐式静/动力（Newton/BFGS、Newmark/HHT、稀疏 $LDL^T$+AMD / 两级聚合 PCG）· **Crisfield Riks 弧长法**（屈曲/软化峰后追踪）· 模态与线性屈曲（Lanczos）· 隐显式内存无缝切换 · **抗震反应谱（SRSS + CQC Der Kiureghian）**· **Rayleigh 阻尼** · **稳态简谐 FRF** |
| **单元与物理场** | 实体（`Hex8` 1/2、`Tet4` 10/13 抗锁死节点压力、`Wedge6` 15）· 壳（`Quad4`/`Tri3` + 1–16 层 `*PART_COMPOSITE`）· 梁/桁架/只拉索（4 纤维 Hughes-Liu 梁 + 浸入式 `CBIS` 耦合）· 离散弹簧/阻尼/质量 · 6-DOF 四元数多刚体/`CNRB` · 3D 空间哈希通用接触（双面/点面/自接触/侵蚀重曝面/绑定）· **热传导/热应力/塑性生热** · **饱和土 Biot $u$–$p$ 固结** · ConWep 爆炸与 NRBC 无反射边界 |
| **材料与状态方程** | 弹性、J2 混合硬化（`*MAT_003/024`）、K&C 混凝土（`*MAT_072R3`）、CSCM 混凝土（`*MAT_159`）、Johnson–Cook（`*MAT_015`）+ 独立 `*EOS`（线性多项式 / Grüneisen / 表格压实）、四类岩土（`*MAT_005/173/193/025`）、Mooney–Rivlin / Ogden 超弹性（`*MAT_027/077_O`）、泡沫（`*MAT_063/057`）、复合层合板（`*MAT_054/055`）、脆性损伤（`*MAT_096`）与 10 准则侵蚀 |
| **结果与生态互操作** | 原生 SP/DP 多卷 **`d3plot` / `d3eigv`** · LSDA **`binout`** · 8 张 LS-DYNA ASCII 与 CSV · 双向 **`dynain`** 与动态接续包（经双精度 LS-DYNA R12 实测续算 `Normal termination`）· 二进制 `1×` **VTU / PVD** · JSONL 遥测与 `sw1/sw2/sw3/pause/stop` 在线控制 |
| **工作站与自动化** | **OpenExplicit Desktop v3.0**（原生零依赖 **WebGL2 GPU 3D 视口**、XYZ 实体剖切截帽、严格 `1×` 真实变形、透明色标截断披露、2×/4× 透明 PNG 导出、**6 大参数化模板工作室**、`d3plot`/`d3eigv` 动画、双求解器曲线 RMSE 对账、`*PARAMETER` DOE 批量扫描、CFL 瓶颈 3D 标红、SSH 远端提交）· **`pyopenexplicit`** 纯标准库 Python SDK |

> **适用边界与诚实原则**：OpenExplicit 聚焦纯拉格朗日结构、冲击、爆炸面压（ConWep）、隐式、抗震与实体多物理场，**不包含**多物质 ALE / 欧拉流体与流固耦合（FSI）。遇到未支持的物理关键字时，`--check-deck` 严格以退出码 `2` 显式拦截并定位行号，绝不静默跳过；所有物理帧输出与 3D 预览默认锁定 **`1×` 真实物理坐标**，色标截断始终同时明示全场真实极值。

---

## 二、直接下载安装（v3.0.0 三端开箱即用）

前往 [**OpenExplicit v3.0.0 发布页**](https://github.com/fhy12130-afk/OpenExplicit/releases/tag/v3.0.0) 直接下载对应平台安装包，并用 `SHA256SUMS.txt` 校验完整性：

| 平台 | 桌面端安装包 | 命令行 / 便携包 | GPU 加速模块 |
|---|---|---|---|
| **Windows x64** | `OpenExplicit-v3.0.0-windows-x64.msi` | `OpenExplicit-v3.0.0-windows-x64-portable.zip` | `openexplicit_cuda.dll`（CUDA 12.8 静态运行时，支持 `sm_75/80/86/89/120+`） |
| **macOS Apple Silicon** | `OpenExplicit-v3.0.0-macos-arm64.dmg` | `OpenExplicit-v3.0.0-macos-arm64-cli.tar.gz` | 内置原生 **Metal GPU v2**（M1–M5 开箱即用，无需装 SDK） |
| **Linux x64** | `OpenExplicit-v3.0.0-linux-x64.AppImage` · `.deb` | `OpenExplicit-v3.0.0-linux-x64-cli.tar.gz` | `libopenexplicit_cuda.so`（CUDA 12.8 静态运行时，仅需系统驱动） |

- **Python SDK 安装**（需 Python ≥ 3.9，零强制第三方依赖，可选 `[hdf5]`）：
  ```sh
  python3 -m pip install ./python          # 基础版（纯标准库 + CLI 调用/D3Plot/Binout/指标）
  python3 -m pip install "./python[hdf5]"  # 附加 NumPy / HDF5 导出支持
  ```

---

## 三、OpenExplicit Desktop v3.0 工程工作站

[Desktop v3.0](desktop/README.md) 基于 Tauri v2 + React 构建（中英双语、明暗主题），将建模、预检、求解监控、3D 后处理与曲线对账整合在同一轻量应用中：

- **模板工作室（Template Studio）**：内置 **6 大参数化工程生成器**——① RC 柱爆炸/轴压（CSCM/K&C，默认纯实体可一键直跑 Metal v2 / CUDA / CPU）、② 悬臂/箱梁（`.k`/`.inp` 静力/模态/动力）、③ Taylor 铜杆高速撞击、④ 铅芯橡胶隔震支座（LRB）、⑤ 火灾热-结构耦合柱、⑥ Mises 浅拱/软化柱 Riks 弧长追踪。改参实时预览卡片与网格规模，一键落盘并自动入队预检。
- **算前预检与 CFL 网格体检**：拖入 `.k`/`.inp`/`.msh` 或整个目录，秒级扫描阻塞关键字（点击跳转源文件上下文）；`--mesh-quality` 10 万单元体检仅 `11 ms`，定位倒置单元、Top-10 CFL 瓶颈与 1%/5% 增质量 `DT2MS` 估算，并在 3D 视口醒目红色高亮。
- **原生 WebGL2 GPU 3D 视口（零第三方 3D 库）**：流畅承载 150k+ 三角面硬件深度缓冲渲染、双面光照、线框叠加与 GPU 颜色 ID 拾取；支持 **交互式 XYZ 剖切面与真实实体截面截帽** 透视内部应力/损伤；物理帧严格 **1× 真实变形**（仅 `d3eigv` 归一化振型提供视觉振幅）；支持 **2× / 4× 透明背景出版级 PNG 导出**（含图例、单位、比例与真实极值披露），无 GL 环境自动优雅回退至 Canvas 2D。
- **全流程分析闭环**：实时 `uPlot` 能量/时间步监控与 `pause/sw1/sw2/sw3/stop` 控制 · 原生多卷 `d3plot`/`d3eigv` 动画播放 · **双求解器曲线对账**（自动对齐计算 Peak / RMSE / NRMSE / 冲量误差并导出 CSV/SVG）· **`*PARAMETER` 1D/2D DOE 扫描**（最多 100 工况自动汇总 `doe_summary.csv`）· SSH 远端 GPU 提交与 LS-DYNA `d3dump` 单步提取向导。

---

## 四、系统架构

```mermaid
flowchart TD
    Studio["Template Studio (6 大参数化模板)"] --> Deck
    Gen["12 例盲测矩阵生成器<br/>tools/gen_v1_validation_matrix.py"] --> IO
    Deck[".k + dynain / .inp / .msh"] --> IO["预检 · 网格体检 · 解析<br/>src/io"]
    IO --> Core["同源力学内核 (实体 / 壳 / 梁索 / 刚体 / 接触 / 载荷)<br/>src/common"]
    Core --> CPU["C++17 ThreadPool<br/>FP64 / FP32 · 子循环"]
    Core --> CUDA["CUDA 17 动态插件<br/>FP64 / FP32 · 子循环 · PCG"]
    Core --> Metal["Apple Metal GPU v2<br/>混合实体 · CSCM · ConWep · NRBC"]
    Core --> Implicit["隐式静/动力 · Riks 弧长 · Lanczos 模态屈曲<br/>抗震反应谱 SRSS/CQC · Rayleigh · FRF<br/>src/implicit"]
    Core <--> Multi["热传导/热应力 · 饱和土 Biot u–p<br/>src/multiphysics"]
    Multi --> Implicit
    CPU --> Out["d3plot · d3eigv · binout · ASCII/CSV<br/>VTU/PVD (1×) · dynain · 动态接续 · JSONL"]
    CUDA --> Out
    Metal --> Out
    Implicit --> Out
    Out --> View["Desktop v3.0 (WebGL2 / XYZ 剖切 / PNG / 曲线对账 / DOE)"]
    Out --> Py["pyopenexplicit Python SDK (D3Plot · Binout · NPZ/HDF5)"]
```

---

## 五、权威精度验证（实测 LS-DYNA R12 与解析解对账）

所有参考数据均来自真实双精度/单精度 LS-DYNA R12 运行或严格解析解，**零调参凑数**，并如实披露已知差异与物理边界（详见 [STRUCTURAL.md](STRUCTURAL.md)）。

### 1. M13–M15 五大进阶工况：真实双精度 LS-DYNA R12 黄金回归（[数据](tests/data/r12_m13_m15_refs.json)）

参考基准为 `ANSYS v221 lsdyna_mpp_dp_msmpi.exe` 双进程 MPP 实跑结果（全 5 例 `Normal termination`），OpenExplicit CPU FP64 自动回归 **12/12 项误差全部 ≤ 1.51%**：

| 算例 | 物理模型 | 验收指标 | R12 实测 | OpenExplicit FP64 | 相对误差 |
|---|---|---|---:|---:|---:|
| [Taylor 铜杆](examples/m13_taylor_jc.k) | `*MAT_015` JC + `*EOS_GRUNEISEN` (190 m/s) | 终长比 $L/L_0$ · 终态内能 (J) | `0.670256` · `39.696` | `0.660162` · `40.110` | **`1.506%`** · **`1.044%`** |
| [桩土 SSI](examples/m13_geotech_ssi.k) | `*MAT_173` Mohr–Coulomb + 隐式转显式 | 峰值水平位移 (mm) · 终态动能 (J) | `5.16733` · `16.525` | `5.13502` · `16.192` | **`0.625%`** · **`2.010%`** |
| [铅芯支座 LRB](examples/m14_lrb_rubber.k) | `*MAT_027` + `*MAT_077_O` + `*MAT_024` | 终态内能 (J) · 外功 (J) | `377.536` · `377.560` | `377.697` · `377.697` | **`0.0427%`** · **`0.0362%`** |
| [CFRP 撞击](examples/m14_cfrp_impact.k) | 4 层 `*PART_COMPOSITE` `*MAT_054` (150 m/s) | 撞击体末速 (m/s) · 末位移 (mm) | `−143.342` · `−17.435` | `−145.180` · `−17.592` | **`1.282%`** · **`0.905%`** |
| [热膨胀杆](examples/m15_thermal_bar.k) | 热传导 + 双向热-力耦合（300→400 K） | 最低温度 (K) · 端位移 (mm) | `300.2034` · `0.601401` | `300.2036` · `0.601402` | **`0.00008%`** · **`0.00023%`** |

### 2. 隐式、模态、屈曲、弧长法、Abaqus 与抗震频域验证（M12 / M19 / M22）

| 验证项目 | 基准来源 | 实测对账结果 |
|---|---|---|
| **M12 悬臂静力 / 10 阶模态 / 4 阶线性屈曲** | 双精度 LS-DYNA R12 | 静位移 `-2.75506 vs -2.755058 mm` · 10 阶频率误差 **`≤ 0.000023%`** · 4 阶屈曲 **`≤ 0.088%`** |
| **M11 混合五域动态重启动回灌 R12** | 双精度 LS-DYNA R12 | 导出接续包在 R12 直跑 `Normal termination`，动能衔接 `149.788 → 149.788 J`（**`0.00%`**） |
| **M15 热传导 / Terzaghi 1D 饱和土固结** | 经典解析解 | 热传导误差 **`0.079%`**；Terzaghi 固结沉降误差 **`≤ 0.45%`** |
| **M19 Crisfield Riks 弧长法** | 解析解 / 3D 软化柱 | Mises 双杆越跃失稳极限荷载误差 **`0.050%`**；3D 软化柱峰后追踪 82 步残差 `2.31×10⁻¹⁰` |
| **M22 Abaqus 超弹 / 预载模态** | 解析解 / 预应力理论 | Neo-Hookean / Mooney–Rivlin / Ogden 单轴误差 **`2.22×10⁻¹⁶`**；预压/无预载/预拉一阶频率 `28.51 / 32.71 / 36.42 Hz` |
| **M22 Rayleigh 阻尼 / 抗震反应谱 / FRF** | 解析解 / 直接法对照 | 显式/隐式对数衰减率误差 **`0.0071% / 0.00084%`**；相邻模态 CQC $\rho_{12}=0.962217$；模态 vs 直接法 FRF 101 频点最大差 **`1.81×10⁻¹⁶ m`** |

### 3. M10 跨领域 12 工况超算 R12 盲测对照表（[参考数据](tests/data/scnet_r12_12cases.json)）

对照基准为昆山超算 16 核 SMP LS-DYNA `R12.1-190`，OpenExplicit 使用 Gather 组装与原始输入卡在 CPU 与 RTX 4080 CUDA 上实跑：

| 编号 | 工况 | 观测量 | SCNet R12 | CPU FP64 | CUDA FP64 | CUDA FP32 |
|---|---|---|---:|---:|---:|---:|
| 01 | 弹性波无反射边界 | ME peak → end (J) | `0.2528 → 0.0099` | `0.2534 → 0.0194` | `0.2534 → 0.0194` | `0.2534 → 0.0194` |
| 02 | 循环 J2（8 点 Hex8） | Fy min/max (kN), IE (J) | `−518.35 / +530.89, 4288.7` | `−518.36 / +531.04, 4288.7` | `−518.36 / +531.04, 4288.7` | `−518.36 / +531.04, 4288.7` |
| 03 | Tet4 `ELFORM=13` 悬臂 | Fx end (kN), IE (J) | `−48.057, 454.59` | `−48.176, 454.58` | `−48.176, 454.58` | `−48.176, 454.58` |
| 04 | L 形组合刚体陀螺 | KE end (J) | `18.6361` | `18.3167` | `18.3167` | `18.3167` |
| 05 | 钢板 ConWep 地爆 | uz min (mm), IE (kJ) | `−66.37, 64.34` | `−65.87, 61.47` | `−65.87, 61.47` | `−65.87, 61.47` |
| 06 | RC 柱 ConWep 空爆 | uz min (mm), IE (J) | `−5.316, 1401.2` | `−4.612, 1354.4` | `−4.664, 1352.5` | `−4.530, 1358.0` |
| 07 | 偏心爆坑柱推覆 | P peak (kN), rebar (kN) | `771.52, 337.5` | `830.80, 329.44` | `830.80, 329.44` | `830.84, 329.63` |
| 08 | 预应力箱梁 | Fz end (kN), IE (J) | `317.23, 2355.0` | `329.32, 2412.8` | `329.32, 2412.8` | `329.32, 2412.8` |
| 09 | RC 梁落锤冲击 | uz min (mm), Fz peak (kN) | `−9.029, 653.96` | `−6.615, 526.28` | `−6.639, 526.28` | `−6.634, 526.28` |
| 10 | 钢管压溃与 `dynain` | Fz peak (kN), IE (J) | `389.22, 5049.9` | `362.21, 5267.0` | `361.02, 4726.5` | `362.08, 4581.4` |
| 11 | 隔震门架 | ux₁ max (mm), Fx peak (kN) | `45.248, 136.71` | `45.319, 136.67` | `45.319, 136.67` | `45.319, 136.67` |
| 12 | 弹体与侵蚀板 | KE peak → end (J) | `2219.8 → 819.96` | `2119.5 → 143.89` | `2119.5 → 143.89` | `2119.5 → 143.79` |

> **已知差异透明说明**：Case 09（详见 [M19 九组物理审计](STRUCTURAL.md#m19-case-09-physical-audit)）显式设置 `SOFT=0` 后峰值接触力接近 R12（`653.90 vs 653.96 kN`），跨中挠度仍有约 `2.31 mm` 偏差；Case 10 薄壁屈曲存在分岔敏感性；Case 12 侵蚀暴露内层接触边界说明见 [M11 逐步复核](STRUCTURAL.md#m11-impact-audit)。

<details>
<summary><b>展开查看 M1–M3d 基础连续体、K&C 混凝土、钢筋梁与受损 RC 柱四方对账详表</b></summary>

| 验证层级与工况 | LS-DYNA R12 基准 | OpenExplicit (CPU / CUDA) | 相对偏差 |
| :--- | :---: | :---: | :---: |
| **M1 线弹性直杆轴压**（`5,000` Hex8，$\delta=1\text{ mm}$） | `1201.081 kN` (`IE = 600.376 J`) | **`1201.082 kN`** (`600.376 J`) | **`0.00006%`** |
| **M2 J2 混合硬化直杆**（`5,000` Hex8，$\delta=2\text{ mm},\,\beta=0.5$） | `961.602 kN` ($\Delta b = 0.152215\text{ mm}$) | **`961.644 kN`** (`0.152217 mm`) | **`0.0042%`** |
| **M3a K&C 单轴压缩软化**（`10 mm` 立方，$-0.6\%$） | 峰值 `-40.349 MPa` · $\delta=1.8559$ | **`-40.455 MPa`** · $\delta=$ **`1.8536`** | **`0.26%` / `0.12%`** |
| **M3a K&C 单轴拉伸断裂**（`10 mm` 立方，$+0.25\%$） | `+3.528 MPa` → `0.000` | **`+3.543 MPa`** → **`0.000 MPa`** | **`0.42%`** |
| **M3a K&C 静水压实 EOS**（$e_v = -0.09494$） | `567.282 MPa` | **`567.248 MPa`** ($K_u = 30.83\text{ GPa}$) | **`0.006%`** |
| **M3a K&C 10 MPa 围压三轴压缩**（$-1.0\%$） | `-94.627 MPa` | **`-94.715 MPa`** | **`0.093%`** |
| **M3b $\phi 16$ 悬臂钢筋大挠度塑性弯曲**（$+15\text{ mm}$） | `354.90 N·m` · `1807.1 N` | **`355.11 N·m`** · **`1839.5 N`** | **`0.06%` / `1.79%`** |
| **M3d 受损 RC 柱（`intact / pre_damaged / crater`）** | 钢筋轴力 `341.3 / 341.5 / 337.5 kN` | **`338.9 / 339.5 / 329.6 kN`** | **`0.58% – 2.34%`** |

</details>

---

## 六、真机硬件性能实测

以下均为完整执行后的真实硬件实测数据（绝不以理论带宽或空闲率换算）：

| 硬件平台 | 模型规模与物理类型 | 后端与精度 | 实测吞吐 / 加速表现 | 显存 / 精度说明 |
|---|---|---|---|---|
| **NVIDIA RTX 4080 16 GB**<br/>（180 W 功耗墙，CUDA 12.1） | `625,000` Hex8 线弹性直杆（23,305 步） | CUDA `FP32 Atomic` | **`0.530 ns/zc`**（端到端 `8.10 s`，`1.89 Gzones/s`） | 显存仅 `135.0 MB`；步速较 6 核 R12 快 **`252×`** |
| **NVIDIA RTX 4080 16 GB** | `625,000` Hex8 J2 弹塑性（23,317 步） | CUDA `FP32 Atomic` | **`0.638 ns/zc`**（端到端 `9.59 s`） | 显存 `152.5 MB` |
| **NVIDIA RTX 4080 16 GB** | **120 万单元实产爆后全模桥墩 `MirrorFull`**<br/>（`589 MB` 原生 `.k` + `dynain`，2,000 步） | CUDA `FP32 Atomic` | **`8.431 ns/elem-cycle`**（积分 `20.16 s` + 解析 `13.05 s`） | 显存仅 **`835.8 MB`**（1.178M K&C + 17.8k 梁 + 53.4k CBIS） |
| **NVIDIA RTX 4080 16 GB** | `20,200` 单元 10× 梯度网格（M22 多速率子循环） | CUDA `Gather` `FP64/FP32` | 16× 单元评估节省率 **`92.48%`**（8× 省 `86.39%`） | 14 组配置与 CPU Gather **逐位零偏差（`0`）** |
| **Apple Silicon M5**<br/>（原生 Metal GPU v2） | `100,000` Hex8 × 500 步（含初始化总墙钟） | Metal v2 `FP32 Atomic` | 弹性 **`6.21 ns/zc`**（**`5.77×`** vs 10 核 CPU）<br/>J2 **`6.68 ns/zc`**（**`5.54×`** vs 10 核 CPU） | 零拷贝统一内存，支持 CSCM / Tet4 / Wedge6 / ConWep / NRBC |
| **多核 CPU（Apple M5 / Linux i3-8100）** | `20,200` 单元 10× 梯度网格（8× 子循环）<br/>`40,000` K&C 单元（1→8 线程） | CPU `Gather FP64` | 8× 子循环实测 **`6.72×`** (M5) / **`8.89×`** (i3-8100)<br/>8 线程扩展 **`4.42×`**（`52.65 ns/zc`） | 多线程与断点续算严格 **`0.0` bit-exact** |

---

## 七、从源码构建与快速上手

### 1. 编译求解器（CMake ≥ 3.24 + C++17）

```sh
# Linux / macOS / Windows 通用（macOS 自动启用原生 Metal v2；检测到 CUDA 自动启用 NVIDIA 后端）
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --parallel 4
ctest --test-dir build -C Release --output-on-failure

# 纯 CPU 构建（关闭 GPU 后端）
cmake -S . -B build_cpu -DCMAKE_BUILD_TYPE=Release -DOPENEXPLICIT_ENABLE_CUDA=OFF -DOPENEXPLICIT_ENABLE_METAL=OFF

# 便携版 CLI + 可选动态 CUDA 插件（不强绑定 CUDA 运行库）
cmake -S . -B build_portable -DCMAKE_BUILD_TYPE=Release -DOPENEXPLICIT_DYNAMIC_CUDA_PLUGIN=ON
```

> Windows 用户可直接在仓库根目录运行 `check.cmd`（自动探测 VS Build Tools 与 CUDA，未装 CUDA 自动回退纯 CPU）。Apple Silicon 真机强制校验 Metal GPU 请设置 `OPENEXPLICIT_REQUIRE_METAL=1`，NVIDIA 真机强制校验 CUDA 请设置 `OPENEXPLICIT_REQUIRE_CUDA=1`。桌面端源码构建说明见 [desktop/README.md](desktop/README.md#build-from-source)。

### 2. 常用工程工作流示例

```sh
# ① 硬件探测、算前关键字预检（不兼容卡返回 exit 2）与网格 CFL 瓶颈体检
./build/openexplicit --detect-hardware --json
./build/openexplicit --check-deck examples/m22_abaqus_multistep_contact.inp --json
./build/openexplicit --mesh-quality examples/m18_gmsh_beam_v4.msh --json --export-initial-vtu initial.vtu

# ② Apple Silicon 原生 Metal GPU v2 运行 CSCM 混凝土 ConWep 爆炸板并输出 d3plot + binout + 1x VTU
./build/openexplicit --backend metal --deck examples/m21_cscm_conwep.k \
  --d3plot out/d3plot --binout out/binout0000 --vtu out/panel.vtu

# ③ Abaqus 两步链式分析（静力预压 → 显式脉冲 + 超弹 + 摩擦接触）
./build/openexplicit --deck examples/m22_abaqus_multistep_contact.inp --json bearing.json

# ④ 抗震反应谱（SRSS + CQC Der Kiureghian）与稳态简谐频响函数（FRF）
./build/openexplicit --deck examples/m22_seismic_frame_rsa.k \
  --response-spectrum examples/m22_design_spectrum.csv --spectrum-dir X --spectrum-out rsa.json --vtu roof.vtu
./build/openexplicit --deck examples/m22_seismic_frame_rsa.k --frf 0:10:101 --frf-method modal --frf-out frf.csv

# ⑤ Crisfield Riks 弧长法与 CPU / CUDA 显式多速率 CFL 子循环
./build/openexplicit --deck examples/m19_mises_truss_riks.inp --pvd path.pvd --json truss.json
./build/openexplicit --backend cuda --assembly gather --deck examples/m19_graded_subcycle.k --subcycle 8 --json graded.json

# ⑥ 动态重启动导出（含 continue_in_lsdyna.k 可直接回灌 LS-DYNA R12 续算）
./build/openexplicit --deck examples/m9_impact.k --steps 150 \
  --d3plot out/d3plot --binout out/binout0000 --save-restart-deck out/stage
```

### 3. Python SDK（`pyopenexplicit`）快速示例

```python
import pyopenexplicit as oe

job = oe.run_deck("examples/m9_impact.k", "impact_run", backend="cpu", d3plot=True, binout=True)
plot = oe.D3Plot(job.out_dir / "d3plot")
state = plot.read_state(-1)
ke = oe.Binout(job.out_dir / "binout0000").read("glstat", "kinetic_energy")
print("末帧节点 0 坐标:", state.coords[0], "末态动能 (J):", ke[-1])
```

<details>
<summary><b>展开查看完整 CLI 参数速查表（v3.0.0）</b></summary>

| 参数 | 默认值 | 说明 |
|---|---|---|
| `--detect-hardware [--json]` | — | 探测 CPU、内存、NVIDIA 驱动、CUDA 插件与 Apple Metal 设备清单 |
| `--check-deck FILE [--json [PATH]]` | — | 算前检查包含文件、参数、关键字与单元公式；遇不支持物理卡返回退出码 `2` |
| `--peek-lines FILE:LINE[:RADIUS]` | 半径 3 | 以 JSON 返回 1 起计源码行上下文 |
| `--mesh-quality FILE` | — | 算前 CFL 与网格质量体检，可配合 `--json [PATH]` 与 `--export-initial-vtu OUT.vtu` |
| `--deck FILE` | — | 求解 LS-DYNA（`.k`/`.key`/`.dyn`）、Abaqus（`.inp`）或配置好的 Gmsh（`.msh`）模型 |
| `--gmsh-config [FILE.json]` | — | 为 Gmsh 网格指定材料与边界 JSON（省略路径时读取同目录 `<stem>.oe.json`） |
| `--backend cpu\|gpu\|cuda\|metal\|auto` | `cpu` | `gpu` 优先 CUDA 其次 Metal；`auto` 允许回退多线程 CPU |
| `--prec fp64\|fp32` / `--assembly gather\|atomic` | `fp64` / `gather` | Metal 固定 `fp32`；`gather` 确定性归约，`atomic` 高吞吐原子散射 |
| `--threads auto\|N` | `1` | CPU 线程池线程数，`auto` 使用全部逻辑处理器 |
| `--subcycle 2\|4\|8\|16` | 关闭 | 启用 CPU / CUDA Gather 显式多速率 CFL 子循环 |
| `--implicit-solver auto\|ldl\|pcg` | `auto` | 隐式线性方程求解器（CPU 稀疏 $LDL^T$ 或 CPU/CUDA 两级聚合 PCG） |
| `--eigout PATH` / `--d3eigv PATH` / `--post-modal N` | `eigout` / `d3eigv` | 模态/屈曲特征值表、二进制振型族与时间积分后残余频率对比 |
| `--rayleigh-alpha A` / `--rayleigh-beta B` | `0` | 全局 Rayleigh 质量/刚度阻尼系数（显式自动含理论 CFL 修正） |
| `--response-spectrum CSV` / `--spectrum-dir X\|Y\|Z` | — | 反应谱分析（配合 `--cqc-damping`、`--spectrum-out rsa.json`、`--vtu`） |
| `--frf FMIN:FMAX:NPTS` / `--frf-method modal\|direct` | `modal` | 稳态简谐频响函数（配合 `--frf-damping`、`--frf-out frf.csv`） |
| `--d3plot PATH` / `--d3plot-prec sp\|dp` / `--d3plot-max-mb N` | `sp` / `1024` | 原生 LS-DYNA 多卷二进制结果（物理帧严格 `1×` 坐标） |
| `--binout PATH` / `--lsdyna-ascii-dir DIR` / `--db-dir DIR` | — | LSDA `binout`、原生 ASCII + `d3hsp` 与 CSV 时程数据库（`--db-dt S` 统一步长） |
| `--vtu FILE.vtu` / `--pvd FILE.pvd` / `--vtk FILE.vtk` | — | 二进制 VTU/PVD 动画或经典 VTK 导出（严格 **`1×` 真实物理变形**） |
| `--save-ckpt FILE` / `--load-ckpt FILE` | — | 同精度无损二进制快照保存与冷启续算 |
| `--save-dynain FILE` / `--save-restart-deck DIR` | — | 导出变形/材料历史 `dynain` 或完整 LS-DYNA 动态续算包 |
| `--ipc-jsonl PATH` / `--control-file PATH` | — | 流式 JSONL 遥测与在线 Sense Switch 控制（`pause`/`resume`/`sw1`/`sw2`/`sw3`/`stop`） |

</details>

---

## 八、仓库结构、演进里程碑与开源协议

<details>
<summary><b>展开查看仓库目录结构与 M0–M23 全 24 里程碑索引</b></summary>

```text
OpenExplicit/
├── apps/fhy_gpufem_bench.cpp        # openexplicit 命令行入口
├── src/
│   ├── common/                      # CPU / CUDA 同源物理核（单元、本构、EOS、CBIS、接触、子循环、体检）
│   ├── io/                          # LS-DYNA / Abaqus / Gmsh 读卡器；d3plot / binout / VTU / dynain / 控制
│   ├── implicit/                    # 稀疏 LDLᵀ/PCG、Newton/BFGS、Newmark/HHT、Riks、Lanczos、反应谱与 FRF
│   ├── multiphysics/                # 实体热传导/热应力/塑性生热与 Biot u–p 孔压固结
│   ├── cpu/                         # 零依赖 C++17 线程池与多线程显式引擎
│   └── gpu/                         # CUDA 显式/隐式/子循环/动态插件；Apple Metal GPU v2 内嵌着色器
├── desktop/                         # OpenExplicit Desktop v3.0（Tauri v2 + React + WebGL2 + 模板工作室）
├── python/                          # 零依赖 pyopenexplicit Python 3.9+ SDK
├── examples/                        # M6–M22 全覆盖可运行工程算例（.k / .inp / .msh / .csv）
├── tests/                           # 26 项 CTest 自动化验证与 R12 黄金参考数据
└── tools/                           # 12 工况盲测生成器与三平台发布打包脚本
```

- **M0–M4（`v0.1`–`v0.4`）**：显式 Hex8、`X0+u` 防吃步、J2/K&C 混凝土、Hughes-Liu 梁、`CBIS`、刚板接触、百万单元桥墩 GPU 实测与多线程 CPU。
- **M5–M10（`v0.5`–`v1.0.0`）**：通用预处理器与 Fail-Closed 预检、混合实体、CSCM/ConWep/NRBC、板壳梁索离散、3D 通用接触、VTU/CSV/双向 `dynain` 与 12 工况 R12 盲测。
- **M11–M16（`v1.1`–`v2.0.0`）**：原生 `d3plot`/`binout`/动态重启动回灌 R12、隐式静/动/模态/屈曲与隐显切换、独立 EOS/JC/岩土/超弹/泡沫/16 层复材、热-力与 Biot 孔压耦合、动态 CUDA 插件与 Tauri v2 桌面端。
- **M17–M20（`v2.1`–`v2.5.0`）**：Apple Silicon 原生 Metal GPU、Abaqus/Gmsh 读卡与 CFL 体检标红、Crisfield Riks 弧长法、显式多步长子循环、GPU 驻留多物理场、`d3plot`/`d3eigv` 播放器、曲线对账、DOE 扫描与 `pyopenexplicit` SDK。
- **M21–M23（`v2.6`–`v3.0.0`）**：实测双精度 R12 M13–M15 黄金回归、Apple Metal GPU v2（CSCM/Tet4/Wedge6/ConWep/NRBC）、Abaqus 两步链式/超弹/接触/热力、抗震反应谱 SRSS/CQC + Rayleigh + FRF、RTX 4080 CUDA GPU 子循环、Desktop v3.0 原生 WebGL2 视口（XYZ 实体剖切 + 2×/4× 透明 PNG）与 6 大参数化模板工作室。

</details>

- **引用**：学术使用请参考仓库根目录 [CITATION.cff](CITATION.cff)。
- **开源协议**：本项目基于 **[MIT License](LICENSE)** 开源，欢迎自由编译、二次开发与工程集成。贡献方式请阅读 [CONTRIBUTING.md](CONTRIBUTING.md)。
