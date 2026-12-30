<div align="center">

# OpenExplicit

**不受特定商业计算软件束缚的开源显式有限元内核**<br/>
**只要手头有算力——无论是消费级显卡还是普通 CPU——都能直接完成高保真非线性结构计算**

[English](README.en.md) · [演进路线图](ROADMAP.md) · [M3b/M3c 结构求解器与验证](STRUCTURAL.md) · [更新日志](CHANGELOG.md) · [贡献指南](CONTRIBUTING.md)

[![License: MIT](https://img.shields.io/badge/License-MIT-crimson.svg)](LICENSE)
![C++17](https://img.shields.io/badge/Standard-C%2B%2B17%20%7C%20CUDA%2017-2563eb)
![Zero Dependencies](https://img.shields.io/badge/Dependencies-Zero-059669)
![Backends](https://img.shields.io/badge/Backends-CPU%20%7C%20CUDA%20GPU-7c3aed)
[![CI](https://github.com/fhy12130-afk/OpenExplicit/actions/workflows/ci.yml/badge.svg)](https://github.com/fhy12130-afk/OpenExplicit/actions/workflows/ci.yml)

</div>

---

## 为什么做 OpenExplicit

在工程结构防灾、冲击动力学与大变形非线性准静态推覆分析里，计算能力长期被两道门槛卡住：

1. **软件与授权绑定**：大量分析流程高度依赖昂贵的商业显式有限元软件和按核计费的 License。没有特定操作系统、没有加密狗或超算队列配额，哪怕手头放着现成的游戏显卡、多核台式机或笔记本，算力也只能闲置。
2. **传统架构难以吃满现代硬件**：许多传统通用求解器以多核 CPU 消息传递为主，在百万自由度、十余万时间步的显式积分中动辄耗时数小时；即便开放了局部用户子程序接口，受限于主循环频繁跨步通信与非物理场环节开销，Amdahl 定律也会把局部加速死死锁在 `1.5×` 左右。

**OpenExplicit** 的初衷非常直接：**把显式有限元计算从特定商业软件和单一硬件形态里彻底解耦出来。**

- **有算力就能跑**：零第三方强制依赖（纯标准 `C++17`，无需 MPI、Boost、Eigen 或任何商业运行时）。一台只有 C++ 编译器的轻薄本（x86_64 或 Apple Silicon ARM64）可以直接用纯 CPU 编译求解；插上任意 NVIDIA 显卡，无需改动任何物理参数即可切换到全显存驻留 CUDA 后端，获得百倍级单步吞吐提升。
- **CPU 与 GPU 同源数学内核**：CPU 与 CUDA 后端共享同一套单元几何、客观旋率、本构方程与双精度步进时钟（[`src/common/`](src/common/)）。确定性模式下，CPU 与 GPU 在 FP64 与 FP32 下均可达到机器精度一致（相对差异 `~10⁻¹⁵`）。
- **物理诚实、逐项对标**：不引入凑结果的经验修正项。每一项单元列式、沙漏控制、弹塑性硬化与断点续算，均通过**理论解析解、CPU↔GPU 双后端对账、以及独立商业求解器（LS-DYNA R12）同等网格四方核验**。

---

## 核心架构与已落地特性（v0.2.0）

```mermaid
flowchart LR
    CLI["CLI (openexplicit)<br/>& C++ Header/Lib API"] --> Core["同源物理与时间积分层 (src/common/)<br/>• 精确体积单点 Hex8 + FB 刚度沙漏<br/>• Jaumann 旋率 + J2 等向/随动混合硬化<br/>• X0 + u 分离防单精度大坐标吃步<br/>• FP64 步进时钟 & 无损二进制快照"]
    Core --> CPU["纯 CPU 后端 (src/cpu/)<br/>Linux · macOS · Windows<br/>x86_64 & ARM64 零依赖直跑"]
    Core --> GPU["CUDA 全驻留后端 (src/gpu/)<br/>SoA 显存布局 · 零每步主机拷贝<br/>Gather 确定性 / Atomic 极致吞吐"]
```

### 1. 硬件无关的双后端与双精度（`CPU | CUDA` × `FP32 | FP64`）
- 构建期由 CMake 自动探测本机是否存在 `nvcc`：无显卡环境自动构建纯 CPU 版本，有显卡环境自动启用 CUDA 并识别本机显卡架构（`CMAKE_CUDA_ARCHITECTURES=native`）。
- 提供两种节点内力组装模式：
  - **`Gather`（确定性无原子汇聚）**：利用预构建的 `Node-to-Corner` CSR 邻接表按固定顺序归约节点力，消除多线程/GPU 浮点原子加法的顺序不确定性，便于严格回归测试与逐比特对账。
  - **`Atomic`（高吞吐原子散射）**：单元核函数算完 8 个角点内力后直接在显存内原子累加至节点力数组，省去角点力中间读写带宽，在百万单元级网格上提供最高吞吐与最低显存占用。

### 2. 大坐标单精度零吃步（`X0 + u` 参考/增量分离）
- 在几米尺度（例如柱顶 $y = 3.0\text{ m}$）的结构准静态推覆中，`FP32` 在 `3.0` 附近的 `1 ULP` 约为 `0.238 μm`；当单步加载增量（如 `0.117 μm/step`）小于 `0.5 ULP` 时，传统“直接存变形后绝对坐标 `x = X0 + u`”的做法会发生致命的浮点吃步停滞。
- OpenExplicit 严格将参考坐标 `X0` 与位移增量 `u` 分离存储，单元局部几何仅通过相对差 `(X0_j - X0_0) + (u_j - u_0)` 求取，同时将步进时钟、位移边界插值与全局能量归约保持在 `FP64`。实测整体平移 `--y-offset 3.0` 后连续运行数万步，与原点模型 `FP32` 结果逐字节一致。

### 3. 更新拉格朗日 Hex8 单元与混合硬化 J2 弹塑性
- **单元与沙漏控制**：精确体积三线性六面体（12 子四面体精确体积与 B 矩阵面积矢量）+ Flanagan-Belytschko 4 模态正交刚度沙漏控制 + 线性/二次体积粘性 + 集中质量显式中心差分（含可变步长半步推进 `kick = 0.5 * (dt_prev + dt_new)`）。
- **线弹性与混合硬化 J2 弹塑性**：
  - `--material elastic`：线弹性本构，内核自动跳过所有塑性历史变量分配与访存。
  - `--material j2`：率无关等向 + 随动混合硬化 J2 弹塑性（对标 `*MAT_PLASTIC_KINEMATIC`），支持屈服强度 $\sigma_{y0}$、切线模量 $E_t$ 与硬化比例系数 $\beta \in [0, 1]$（$\beta=1$ 纯等向硬化，$\beta=0$ 纯随动硬化，$\beta=0.5$ 混合硬化）。应力张量 $\boldsymbol{\sigma}$ 与 6 分量偏背应力张量 $\boldsymbol{\alpha}$ 均采用客观 Jaumann 率更新，并对纯刚体旋率使用精确有限转动解析解防止屈服面漂移。

### 4. 逐比特无损（Bit-Exact）二进制断点续算
- 支持任意时刻将完整显式状态落盘（`--save-ckpt`）并冷启动恢复续算（`--load-ckpt`），对超长准静态计算、抢占式算力调度与跨阶段接棒至关重要。
- 快照格式包含版本魔数、精度、网格拓扑哈希、物理参数指纹与整包 `64-bit FNV-1a` 完整性校验尾，自动拦截错配网格、篡改参数或截断文件；同时支持在重启时无损切换 `Gather ↔ Atomic` 组装模式。

---

## 精度对账与真机性能实测

### 1. 四方精度对账（解析解 vs OpenExplicit CPU vs OpenExplicit CUDA vs LS-DYNA R12）

基准算例：`0.20 m × 1.00 m × 0.20 m` 轴压直杆（`Mesh-S`: `10×50×10 = 5,000` Hex8 单元，$E = 30\text{ GPa},\, \nu = 0.20,\, \rho = 2400\text{ kg/m}^3$，五次平滑位移加载 $T = 20\text{ ms}$）。

| 验证工况 | 对照基准 | 终态轴向反力 (kN) | 轴向应力 $\sigma_{yy}$ (MPa) | 横向膨胀 $\Delta b$ / $u_x$ (mm) | 等效塑性应变 $\bar{\varepsilon}^p$ | 终态内能 $IE$ (J) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **M1 线弹性**<br/>($\delta = 1.0\text{ mm}$) | 小变形解析解 | `1200.000` | `-30.0000` | `0.040000` | `0` | `600.000` |
| | LS-DYNA R12 (`MAT_001`) | `1201.081` | `-30.0188` | `0.040025` | `0` | `600.376` |
| | **OpenExplicit CPU FP64** | **`1201.082`** | **`-30.0188`** | **`0.040025`** | **`0`** | **`600.376`** |
| | **OpenExplicit CUDA FP32 Gather** | **`1201.082`** | **`-30.0188`** | **`0.040025`** | **`0`** | **`600.376`** |
| **M2 J2 混合硬化**<br/>($\delta = 2.0\text{ mm}$,<br/>$\sigma_{y0}=20\text{ MPa}$,<br/>$E_t=3\text{ GPa},\,\beta=0.5$) | 小变形解析解 | `960.000` | `-24.0000` | `0.152000` | `1.200000e-3` | `1440.000` |
| | LS-DYNA R12 (`MAT_003`) | `961.602` | `-24.0035` | `0.152215` | `1.201886e-3` | `1441.340` |
| | **OpenExplicit CPU FP64** | **`961.644`** | **`-24.0036`** | **`0.152217`** | **`1.201882e-3`** | **`1441.347`** |
| | **OpenExplicit CUDA FP32 Gather** | **`961.645`** | **`-24.0036`** | **`0.152217`** | **`1.201882e-3`** | **`1441.347`** |

- **跨后端一致性**：在 `5,000` 单元完整 `4,660+` 步积分后，`CPU ↔ CUDA Gather` 在同精度下的终态场相对差异低至 **`2.9 × 10⁻¹⁵`**。
- **与 LS-DYNA R12 偏差**：线弹性反力相对误差 **`0.00006%`**；J2 混合硬化弹塑性反力相对误差 **`0.0042%`**、应力误差 **`0.00046%`**、塑性体积不可压缩横向膨胀偏差仅 **`2 nm`**。
- **断点续算零跳变**：在 `5,000` 单元与 `625,000` 单元（快照 `148.17 MB`）上执行 `0→10 ms` 存盘退出、`10→20 ms` 冷启动恢复续算，与 `0→20 ms` 连续直跑相比，`CPU FP64/FP32` 与 `CUDA Gather FP64/FP32` 的全部场变量差异严格为 **`0.0`（bit-exact）**。

### 2. 62.5 万六面体单元 GPU 吞吐实测

测试网格：`Mesh-L`（`50×250×50 = 625,000` Hex8 单元，`645,201` 节点，`~193.6 万` 自由度），完整积分 `20 ms`（超过 `23,300` 步，总计 **`1.457 × 10¹⁰` zone-cycles**）。<br/>
测试硬件：NVIDIA GeForce RTX 4080 16 GB（**锁功耗上限 180 W**），Windows 11，MSVC 19.38 + CUDA 12.1。

| 本构模型 | 运行后端与精度 | 组装模式 | 总步数 | 纯积分耗时 (s) | 端到端总耗时 (s) | 单区步耗时 (`ns/zone-cycle`) | 吞吐率 (`Gzones/s`) | 求解器显存占用 |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 线弹性 (`elastic`) | **CUDA FP32** | `Atomic` | `23,305` | `7.727` | **`8.100`** | **`0.530`** | **`1.89`** | **`135.0 MB`** |
| 线弹性 (`elastic`) | **CUDA FP32** | `Gather` | `23,305` | `13.346` | **`13.606`** | **`0.916`** | **`1.09`** | `187.1 MB` |
| J2 混合硬化 (`j2`) | **CUDA FP32** | `Atomic` | `23,317` | `9.302` | **`9.592`** | **`0.638`** | **`1.57`** | **`152.5 MB`** |
| J2 混合硬化 (`j2`) | **CUDA FP32** | `Gather` | `23,317` | `14.787` | **`15.148`** | **`1.015`** | **`0.99`** | `204.7 MB` |
| 线弹性 (`elastic`) | CUDA FP64 *(2,000 步)* | `Gather` | `2,000` | `7.728` | `8.041` | `6.182` | `0.16` | `320.8 MB` |

> 注：消费级 Ada 架构显卡（RTX 4080）硬件 `FP64:FP32` 算力比为 `1:64`，借助 `X0 + u` 分离与 `FP64` 时钟/归约混合精度设计，`CUDA FP32` 在保持工程四方对账精度的同时，仅占用约 **`150 MB`** 显存即可在 **10 秒内**跑完 62.5 万单元、2.33 万步的完整三维弹塑性分析。

---

## 快速开始

### 环境要求
- **必选**：`CMake >= 3.24` + 任意支持 `C++17` 的编译器（GCC 9+ / Clang 11+ / AppleClang / MSVC 2019+）
- **可选**：`CUDA Toolkit >= 11.8`（用于启用 NVIDIA GPU 后端；无 CUDA 时自动构建纯 CPU 后端）
- **可选**：`Python >= 3.8`（仅用于运行 `tools/` 下生成独立对照 `.k` 输入卡的辅助脚本）

### 1. 纯 CPU 编译与自检（Linux / macOS / Windows 通用，无需显卡）

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DOPENEXPLICIT_ENABLE_CUDA=OFF
cmake --build build -j4
ctest --test-dir build --output-on-failure -V
```

### 2. 启用 CUDA GPU 后端编译与自检（Linux / Windows）

```bash
# 默认自动识别本机安装的 NVIDIA 显卡架构 (native)
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j4
ctest --test-dir build --output-on-failure -V

# 如在无卡编译机上交叉构建或需指定架构（如 RTX 40 系 sm_89 / RTX 30 系 sm_86 / A100 sm_80）：
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_CUDA_ARCHITECTURES=89
```

Windows 用户也可在仓库根目录直接双击或命令行运行 `check.cmd`：脚本会自动定位 Visual Studio Build Tools 与 CUDA（若未安装 CUDA 则自动回退为纯 CPU 编译并跑完 CTest 验收套件）。

---

## 命令行使用示例

### 基础运行（CPU 与 GPU 一键切换）

```bash
# 1) 在任意电脑上用纯 CPU 跑 5,000 单元线弹性轴压基准，导出时程 CSV 与汇总 JSON
./build/openexplicit --mesh s --backend cpu --prec fp64 --csv history.csv --json summary.json

# 2) 用 GPU (FP32 Atomic) 跑 625,000 单元混合硬化 J2 弹塑性全过程 (20 ms)
./build/openexplicit --mesh l --backend gpu --prec fp32 --assembly atomic \
  --material j2 --sigy 2e7 --etan 3e9 --beta 0.5 --delta 0.002 --tend 0.020

# 3) 循环往复加载（纯随动硬化 beta=0 观察包辛格效应）
./build/openexplicit --mesh s --material j2 --profile cyclic --beta 0 --delta 0.002 --csv cyclic.csv
```

### 无损二进制断点保存与冷启动续算

```bash
# 先算到 10 ms 存盘退出
./build/openexplicit --mesh s --material j2 --delta 0.002 --tend 0.010 --save-ckpt half.bin

# 随时从 half.bin 冷启动恢复，继续算完 10 -> 20 ms（结果与一次算到底逐比特一致）
./build/openexplicit --mesh s --material j2 --delta 0.002 --load-ckpt half.bin --tend 0.020 \
  --csv resumed.csv --json resumed.json
```

### 主要 CLI 参数速查

| 参数 | 默认值 | 说明 |
| :--- | :--- | :--- |
| `--mesh s\|l\|custom` | `s` | 预设网格 `s` (`10×50×10`)、`l` (`50×250×50`) 或 `custom`（配合 `--nx --ny --nz`） |
| `--backend cpu\|gpu` | `cpu` | 选择 CPU 后端或全驻留 CUDA GPU 后端 |
| `--prec fp32\|fp64` | `fp64` | 场变量精度（时间步进钟、边界位移与能量归约始终保持 `FP64`） |
| `--assembly gather\|atomic` | `gather` | `gather` 为确定性 CSR 汇聚；`atomic` 为高吞吐原子散射 |
| `--material elastic\|j2` | `elastic` | 线弹性或率无关等向/随动混合硬化 J2 弹塑性 |
| `--sigy --etan --beta` | `2e7 3e9 0.5` | J2 初始屈服应力 (Pa)、单轴切线模量 (Pa)、等向硬化占比 `[0, 1]` |
| `--profile monotonic\|cyclic` | `monotonic` | 单调五次平滑压缩或三段往复拉压加载 |
| `--delta --ramp --tend` | `0.001 0.020 0.020` | 位移幅值 (m)、加载爬坡时长 (s)、计算终止物理时间 (s) |
| `--dt --tssfac --cfl-every` | `0 0.8 1` | `--dt 0` 启用自动 CFL 步长控制，安全系数 `tssfac`，每 `K` 步更新 |
| `--qm --q1 --q2 --damping` | `0.05 1.5 0.06 0` | 刚度沙漏系数、二次/线性体积粘性与质量比例阻尼 (1/s) |
| `--save-ckpt --load-ckpt` | 空 | 保存终态或加载断点续算的二进制快照路径 |
| `--csv --json --sample-every` | 空 | 输出采样时程表与终态统计摘要（所有物理量严格采用国际单位制 SI） |

---

## 仓库目录结构

```text
OpenExplicit/
├── CMakeLists.txt              # 跨平台构建入口（自动探测 CUDA，支持纯 CPU 零依赖回退）
├── check.cmd                   # Windows 一键编译与 CTest 验收脚本（自动适配 VS / CUDA / 纯 CPU）
├── check.cu                    # CUDA 设备与核函数启动冒烟自检
├── apps/
│   └── fhy_gpufem_bench.cpp    # openexplicit 命令行驱动与 CSV/JSON/断点调度入口
├── src/
│   ├── common/                 # CPU 与 CUDA 100% 共用的物理与数据结构头文件
│   │   ├── types.hpp           # 基础向量类型、运行模式枚举与 openexplicit 命名空间
│   │   ├── mesh.hpp            # 结构网格生成、边界掩码与 Node-to-Corner CSR 构建
│   │   ├── solver_config.hpp   # 物理参数校验、五次加载曲线与双精度步进时钟
│   │   ├── fields.hpp          # SoA 物理场布局（无塑性时零额外内存分配）
│   │   ├── hex8.hpp            # 精确体积单点 Hex8 几何、应变率、沙漏控制与粘性
│   │   ├── j2.hpp              # Jaumann 客观旋率与混合硬化 J2 径向返回本构
│   │   └── checkpoint.hpp      # 带拓扑/参数哈希与 FNV-1a 校验尾的无损二进制快照
│   ├── cpu/                    # 纯标准 C++17 显式时间步循环实现
│   └── gpu/                    # 全显存驻留 CUDA 显式内核（Gather / Atomic 双路径）
├── tests/                      # CTest 自动化物理与数值验收套件
│   ├── test_hex8_unit.cpp      # 单单元体积、刚体平移旋转客观性、沙漏正交与大坐标平移不变性
│   ├── test_m1_bar_5k.cpp      # M1 5,000 单元线弹性轴压精度与 CPU↔GPU 一致性测试
│   ├── m2_material.hpp         # M2 J2 单轴/纯剪/包辛格往复与刚体旋转本构单测
│   └── test_m2_j2_restart.cpp  # M2 5,000 单元弹塑性、断点逐比特全等与损坏拦截测试
└── tools/                      # 独立验证辅助工具（生成可交叉核对的标准输入卡）
    ├── gen_m1_lsdyna_deck.py
    └── gen_m2_lsdyna_deck.py
```

---

## 演进路线图（Roadmap）

完整技术规划见 [ROADMAP.md](ROADMAP.md)：

- [x] **M1 · 线弹性显式内核与双后端地基**：更新拉格朗日 Hex8、精确体积刚度沙漏、`X0 + u` 防单精度吃步、`CPU / CUDA` × `Gather / Atomic` 四方对账。
- [x] **M2 · 非线性历史状态与无损断点续算**：混合硬化 J2 弹塑性（客观 Jaumann 率 + 背应力张量）、逐比特无损二进制 Checkpoint/Restart、准静态加载速率敏感性基准。
- [ ] **M3 · 钢筋混凝土非线性损伤与耦合结构推覆**：
  - **M3a**：三强度面混凝土损伤软化本构 + 多段压实状态方程（EOS）+ 侵蚀准则 + 外部初态场无缝接棒读取器。
  - **M3b**：4 积分点 Hughes-Liu 抗弯钢筋梁单元 + 浸入式梁-固动量耦合（支持宿主混凝土侵蚀自动解绑）。
  - **M3c**：刚性加载板铰支边界、网格分桶双向摩擦接触、重力与可控质量缩放。
- [ ] **M4 · 通用网格生态与多核 CPU / 多卡扩展**：开放通用非结构网格读写（`.k` / `.inp` / VTK / HDF5 导出，严格 `1×` 真实变形尺度）与多线程 CPU 并行后端（OpenMP / C++ 线程池），让没有独立显卡的多核 CPU 机器同样吃满全部核心算力。

---

## 开源协议与参与贡献

本项目采用 **[MIT License](LICENSE)** 开源——你可以自由地在个人电脑、实验室工作站、云服务器或商业项目中编译、修改和集成 OpenExplicit，无需担心任何软件许可证锁死你的算力。

欢迎提交 Issue 或 Pull Request！在贡献新单元、新本构或硬件后端优化前，请先阅读 [CONTRIBUTING.md](CONTRIBUTING.md) 中的物理对标与跨后端一致性准则。
