# OpenExplicit 演进路线图 (Roadmap)

M0–M23 共 24 个里程碑，按单元、材料、耦合和整体验证分层记录。CPU 与 CUDA 共用物理内核，具体运行环境及验证范围见[结构求解器手册](STRUCTURAL.md)。

---

## M0 · CUDA 构建与设备检查

- [x] 用 [CUDA 冒烟测试](check.cu)核验编译、设备执行和 CTest 接线。

## M1 · 线弹性显式内核与跨后端数值地基（已完成 · `v0.1`）
- [x] 更新拉格朗日单点积分三线性六面体（`Hex8`），双线性面精确体积与精确面法向积分梯度。
- [x] Flanagan-Belytschko 4 模态正交刚度沙漏控制与线性/二次体积粘性。
- [x] `X0 + u` 参考坐标与增量位移分离架构 + `FP64` 双精度步进时钟，根治米级大坐标下 `FP32` 微小位移吃步。
- [x] `CPU` 与 `CUDA` 双后端，`Gather`（确定性 CSR 汇聚）与 `Atomic`（高吞吐原子散射）双组装路径。
- [x] 5,000 单元四方对账（对 LS-DYNA R12 相对误差 `0.00006%`）与 625,000 单元全驻留显存性能基准（180 W RTX 4080 端到端 `8.10 s` / `0.530 ns/zone-cycle`）。

## M2 · 非线性历史状态管理与无损断点续算（已完成 · `v0.2`）
- [x] 率无关等向 + 随动混合硬化 J2 弹塑性本构（对标 `*MAT_PLASTIC_KINEMATIC`），支持单调与往复加载（反力对账误差 `0.0042%`）。
- [x] 柯西应力张量与 6 分量偏背应力张量的客观 Jaumann 旋率更新（含纯旋率精确有限转动积分）。
- [x] 线弹性零额外内存开销的按需 SoA 塑性历史场管理。
- [x] 带拓扑哈希、物理设置哈希与 `64-bit FNV-1a` 校验尾的无损二进制断点续算（`CPU` 与 `CUDA Gather` 冷重启 `0.0` bit-exact，支持跨组装模式转换）。
- [x] 准静态加载爬坡速率敏感性与应力波塑性过冲定量基准。

## M3 · 钢筋混凝土非线性损伤、梁固耦合与结构残余承载力推覆（已完成 · `v0.3`–`v0.4`）
- [x] **M3a · 混凝土压力相关三强度面损伤与状态方程**
  - K&C Release III（对标 `*MAT_CONCRETE_DAMAGE_REL3`，`40.43 MPa`）三强度面（初始屈服面 / 极限强度面 / 残余强度面）+ Willam-Warnke 偏平面角函数 + 非关联塑性剪胀 + 裂缝带宽断裂能正则化（`wc = 25.4 mm`）。
  - 10 点折线体积压实状态方程（Tabulated Compaction EOS）与对数体积/最大主应变侵蚀删除准则（`*MAT_ADD_EROSION`）。
  - 15 槽 `*INITIAL_STRESS_SOLID`（`NINT=1, NHISV=8, LARGE=1, IVEFLG=1`）ASCII 初态场双向无损读写接棒。
- [x] **M3b · 抗弯钢筋笼与浸入式梁-固动量耦合**
  - 6 自由度 4 纤维积分点圆形截面 Hughes-Liu 抗弯钢筋梁单元（含轴力-双剪精确向后欧拉混合硬化返回映射与 `*INITIAL_STRESS_BEAM` 60 字段初态导入）。
  - 浸入式梁-固（`*CONSTRAINED_BEAM_IN_SOLID`，`CBIS`）辅助节点质量加权动量耦合内核，宿主混凝土单元侵蚀后自动永久解绑且不误重绑邻近单元。
- [x] **M3c · 边界接触与准静态全局控制**
  - 允许 `RZ` 自由偏心转动（或锁转）的有限尺寸刚性加载板 + 二维网格分桶与高度包围盒剔除的双向 `SOFT=1` 罚函数库仑摩擦接触（侵蚀后自动暴露内层新接触面）。
  - 全局时变质量比例阻尼（`*DAMPING_GLOBAL`）、重力体力场（`*LOAD_BODY_Y`）、截面内力监测平面（`*DATABASE_CROSS_SECTION_PLANE`）与选择性临界步长质量缩放（`DT2MS`）+ 耦合系统 `0.0` bit-exact 二进制断点续算。
- [x] **M3d · 受损钢筋混凝土柱残余承载力对标与百万单元实产模型验证**
  - 内置与 `.k` 生成双路径完好（`intact`）、偏心爆损（`pre_damaged`）与侧向爆坑（`crater`）RC 柱轴压推覆验证：与 LS-DYNA R12 同网格直跑对账，完整复现残余承载力单调退化、中截面钢筋轴力重分布（钢筋轴力误差 `0.58%–2.34%`）及刚性压板向爆坑侧偏心倾转。
  - **百万单元级真实爆后桥墩全模实测（`D1_MirrorFull_W1p5/main.k`，`589 MB`）**：零修改单遍导入 `1,177,674` 个 K&C 实体 + `17,774` 根钢筋梁 + `1,352` 个刚板单元及全量 `dynain` 爆后残余应力历史，在锁 180 W RTX 4080 上仅占 **`835.8 MB` 显存**（远低于 8 GB 主流显卡上限），耦合步速达 **`8.43 ns/elem-cycle`**（较 6 核 LS-DYNA R12 `133.5 ns/zc` 提速约 `16×`），并内嵌 `sm_89` PTX 保障新一代显卡 JIT 前向兼容。

## M4 · 开放网格生态与多核 CPU 算力普惠（已完成 · `v0.4`）
- [x] **零依赖多线程 CPU 并行后端（`--threads N|auto`）**：纯标准 `C++17` 常驻线程池同时加速直杆与耦合结构求解器；`Gather` 模式下 `1 / 2 / 4 / 8` 线程与跨线程断点续算保持 **100% 逐比特一致（`0.0` bit-exact）**，`Atomic` 模式采用无锁硬件原子累加并通过 TSan/ASan 验证（Apple Silicon M5 笔记本 4 万单元 K&C `FP64` 8 线程提速 `4.42×` 至 `52.65 ns/zc`）。
- [x] **单遍流式非结构网格读取与 `1×` 真实尺度开放格式导出**：
  - `src/io/k_reader.hpp`：高速单遍解析自由逗号格式与无空格紧贴定宽格式（`10I8` / `I8+3F16` / `8F10` / `5F16`）LS-DYNA `.k` + `dynain` 耦合输入卡（`589 MB` 百万单元实产文件解析仅需 `~13 s`）。
  - `src/io/vtk_writer.hpp`：零依赖导出包含六面体实体（`VTK_HEXAHEDRON`）与钢筋梁（`VTK_LINE`）的 VTK 非结构网格场文件，**严格锁定 `1×` 真实物理变形尺度（`X0 + u`）**。

## M5 · 通用 `.k` 预处理器、多部件多材料、6-DOF 多刚体与混合抗锁定实体（已完成 · `v0.5.0`）
- [x] 递归 `*INCLUDE` / `*INCLUDE_PATH[_RELATIVE]`、`*PARAMETER[_LOCAL]` 与 `*PARAMETER_EXPRESSION[_LOCAL]` 表达式引擎、`*DELETE_PART` / `*DELETE_ELEMENT_*` 及 `--check-deck` 严格 Fail-Closed 兼容性预检报告。
- [x] 多部件异质材料表（弹性 / J2 / 多强度等级 K&C 混凝土混编）、三向选择性体载荷（`*LOAD_BODY_{X,Y,Z,PARTS}`）、任意法向空间截面力（`*DATABASE_CROSS_SECTION_PLANE`）。
- [x] 混合三维实体拓扑：`Hex8`（`ELFORM=1` 单点沙漏 / `ELFORM=2` 8 点选择减缩积分）、`Wedge6`（`ELFORM=15` 退化五面体）、`Tet4`（`ELFORM=10` 单点 / `ELFORM=13` 按材料隔离的节点压力平均抗体积锁定四面体，锁死剪力下降 `61.6%`）及原生混合单元 VTK 导出。
- [x] 6-DOF 四元数多刚体动力学（能量与空间角动量精确守恒隐式中点旋转积分）：统一支持 `*MAT_RIGID`、`*CONSTRAINED_RIGID_BODIES`、`*CONSTRAINED_EXTRA_NODES_*`、`*CONSTRAINED_NODAL_RIGID_BODY[_SPC]`、`*BOUNDARY_PRESCRIBED_MOTION_RIGID` 与 `*LOAD_RIGID_BODY`，含 v2 多高斯点与刚体无损断点续算。

## M6 · 动态率相关本构、CSCM 盖帽混凝土、ConWep 爆炸冲击与无反射边界（已完成 · `v0.6.0`）
- [x] `*MAT_024` 分段线性硬化率敏感钢材、`*MAT_003` Cowper-Symonds 率效应、`*MAT_072R3` `LCRATE` 动态增强因子（DIF）、`*MAT_159`（`CSCM`）连续面盖帽混凝土模型（FHWA 自动生成与显式全卡输入 + `IRATE` 粘塑性）、10 准则复合 `*MAT_ADD_EROSION`（`NCS` / `NUMFIP`）与 v3 无损断点续算。
- [x] ConWep 地爆（`BLAST=1`）与空爆（`BLAST=2`）斜入射冲击波（`*LOAD_BLAST_ENHANCED` + `*LOAD_BLAST_SEGMENT[_SET]`，压力与冲量对 R12 偏差 `0.015%–0.40%`）、瞬态跟随面压力（`*LOAD_SEGMENT[_SET]`）、曲线节点力/力矩、初速度场（`*INITIAL_VELOCITY[_GENERATION]`）与 Lysmer-Kuhlemeyer 无反射透射边界（`*BOUNDARY_NON_REFLECTING`）。参阅[算例与验证范围](STRUCTURAL.md#m6-dynamic-materials-and-loads)。
- [x] 全平台 CPU 多线程（macOS / Linux GCC 13 / Windows MSVC）与 NVIDIA RTX 4080 CUDA GPU 对照及中场重启逐比特/机器精度验证。

## M7 · 工程结构单元层：板壳、多截面梁与桁架、只拉预应力钢束索与离散弹簧阻尼器（已完成 · `v0.7.0`）
- [x] 4 节点 Belytschko-Tsay 壳（`ELFORM=2`，含扭曲翘曲修正、钻孔刚度与正交沙漏控制）与 3 节点 `C0` 三角壳（`ELFORM=4`）、`NIP=2..9` 厚度分层平面应力弹塑性（`*MAT_001` / `*MAT_003` / 率敏感 `*MAT_024`）、壳面跟随压力与 ConWep 爆炸冲击波加载。
- [x] 矩形/圆管/工字形/箱形与截面合力梁（`ELFORM=1,2` + `*INTEGRATION_BEAM`）、三维轴力桁架（`ELFORM=3`）、只拉预应力钢束索（`ELFORM=6` + `*MAT_071`）、离散弹簧/粘滞与非线性滞回阻尼器（`*ELEMENT_DISCRETE` `S01/S02/S04/S05/S08`）及集中节点质量（`*ELEMENT_MASS[_NODE_SET]`）。
- [x] 跨实体-板壳-梁索-离散-刚体共用物理节点 6-DOF 统一耦合装配、`1×` 真实变形尺度原生壳/线单元 VTK 导出、向后兼容 v1–v3 的 v4 无损断点续算，以及全平台多线程 CPU 与 NVIDIA RTX 4080 CUDA GPU 对照验证（参阅[混合结构算例](examples/m7_mixed.k)与[验证记录](STRUCTURAL.md#m7-verification)）。

## M8 · 三维空间哈希通用多体摩擦接触、单面自接触、侵蚀暴露面重构与异构网格绑定（已完成 · `v0.8.0`）
- [x] CPU 与 CUDA 全驻留同源三维空间哈希宽相（含超大面片溢出链表）+ 双线性 `Quad4` Newton/边界约束与 `Tri3` 重心窄相投影：统一支持 `*CONTACT_[AUTOMATIC_]SURFACE_TO_SURFACE`、`*CONTACT_[AUTOMATIC_]NODES_TO_SURFACE`、`*CONTACT_AUTOMATIC_SINGLE_SURFACE` 单面屈曲折叠自接触、`*CONTACT_ERODING_*` 侵蚀实时外表面重构及 `*CONTACT_TIED_*` 非匹配异构网格绑定（保留原有 M3c `+Y` 刚板快速路径兼容）。
- [x] `SOFT=0/1` 接触罚刚度与异质模量折减、速度相关库仑粘滑摩擦弹簧、有限间隙力偶矩精确平衡（自由碰撞线动量与空间角动量漂移 `< 1e-10`）、6-DOF 刚体接触力螺旋耦合、按接口三向接触合力输出及向后兼容的 v5 无损断点续算（参见[斜向落锤算例](examples/m8_oblique_drop.k)与[四组 R12 对照记录](STRUCTURAL.md#m8-verification)）。

## M9 · 现代二进制场动画、八表时程数据库与全耦合双向 `dynain` 重启动生态（已完成 · `v0.9.0`）
- [x] 零依赖二进制 XML `.vtu` 与 `.pvd` 时间序列动画（原生支持混合三维实体、板壳、梁索、离散单元、刚体网格与侵蚀标记，GPU 按需增量回传），严格锁定 **`1×` 真实物理变形尺度（`X0 + 1.0 * u`）**。
- [x] 按各卡独立时间间隔或统一采样频率输出 LS-DYNA 兼容 `glstat`、`matsum`、`spcforc`、`rcforc`、`rbdout`、`nodout`、`secforc`、`elout` 八张 SI 制 CSV 时程数据库（冲击全程总能量守恒偏差 `0.0022%`）。
- [x] 实体（`1/2/8` 积分点，含 J2 / `MAT_024` / K&C / `CSCM`）、梁索与分层板壳（`*INITIAL_STRESS_SHELL`）的完整双向 `dynain` 初态导出与重导入接棒（含变形外部节点与 `*DELETE_ELEMENT_*`，跨阶段平衡内力相对跳变 `3.0e-10`；参见[混合冲击算例](examples/m9_impact.k)与[输出规范](STRUCTURAL.md#m9-output-and-springback)）。

## M10 · 跨领域工程盲测与关键字手册（已完成 · `v1.0.0`）
- [x] [生成 12 份原始工况输入卡](tools/gen_v1_validation_matrix.py)，以昆山超算 16 核 LS-DYNA R12.1-190 结果为基准，完成四线程 CPU 与 NVIDIA RTX 4080 CUDA `FP64 / FP32` 全套 48 条轨迹实测与误差边界记录（见 [STRUCTURAL.md](STRUCTURAL.md#m10-validation-matrix)）。
- [x] 修正梁固耦合对协调运动的耗散、CSCM 压损起点与损伤后的沙漏力，增加单元测试及钢管压溃 `dynain` 回读。
- [x] 增补[关键字、卡片与单元公式手册](STRUCTURAL.md)，同步中英文 CLI、架构及性能说明。
- [x] 完成三平台编译（macOS AppleClang、Linux GCC 13 `-Werror`、Windows MSVC `/W4` + NVCC 12.1 `sm_89`）、RTX 4080 全套 15/15 CTest 及百万单元桥墩 `D1_MirrorFull_W1p5` `v1.0.0` GPU 回归验证。

## M11 · LS-DYNA 原生输出、动态接续与运行控制（`v1.1.0`）
- [x] 实现四字节和八字节 `d3plot` 分卷读写、LSDA `binout` 读写、八份 ASCII 时程与 `d3hsp`，并用 R12.1-190 原始文件、ParaView 6.2.0 (`vtkLSDynaReader`) 与独立 Python `d3plot` 读取器双向实测通过。
- [x] 生成变形网格、速度、应力历史与侵蚀状态的[动态接续包](STRUCTURAL.md#m11-native-output-and-dynamic-restart)，并在 `dell-4080` 实测通过双精度 LS-DYNA R12 直接接续（`m11_ref.k` 混合域 GPU→R12 动能 `149.788 J → 149.788 J` 零跳变 `Normal termination`，`case12` CSCM+8单元侵蚀 `Normal termination`）。
- [x] 增加 `--ipc-jsonl` 实时进度流与 `--control-file` 热控文件（`pause`/`resume`/`sw1`/`sw2`/`sw3`/`stop`）。
- [x] [逐步复核第 09、12 例](STRUCTURAL.md#m11-impact-audit)，修正 CSCM 子步累积损伤上限（并消除 NVCC `#20011-D` 主机重载告警，达成 MSVC `/W4` + NVCC 12.1 40/40 目标 0 告警）。

## M12 · 隐式分析、特征值与隐显式切换（`v1.3.0`）

- [x] Newton / BFGS 静力、Newmark / HHT-α 动力、自适应步长、稀疏 LDLᵀ 和两级聚合 PCG。CUDA 路径承担 PCG 稀疏乘法及归约。
- [x] 块移位反演 Lanczos、线性屈曲、`eigout` / `d3eigv`、曲线控制的内存交接、结构检查点 v6 和终态残余模态。
- [x] [R12 悬臂梁对照与混凝土冲击测试](STRUCTURAL.md#m12-verification)：完成 macOS AppleClang、Ubuntu GCC 13 `-Werror` 与 NVIDIA RTX 4080（MSVC `/W4` + NVCC 12.1 零告警、GPU PCG 实测）全平台验收，且 `d3eigv` 已在 ParaView 6.2.0 (`vtkLSDynaReader`) 零报错读取全部 10 阶模态。

## M13 · 冲击材料、独立状态方程与岩土相互作用（`v1.5.0`）

- [x] 偏应力、EOS 和失效判定分层。按材料所需字段组织积分点历史，接入结构检查点 v6、dynain、VTU 和 d3plot。
- [x] Johnson–Cook 实体、壳与梁，三种独立 EOS，以及土与泡沫、Mohr–Coulomb、Drucker–Prager 和地质盖帽实体。
- [x] 完成 macOS AppleClang（17/17 CTest + ASan/UBSan）、Ubuntu GCC 13 `-Werror` 与 NVIDIA RTX 4080（MSVC `/W4` + NVCC 12.1 零告警、CPU↔CUDA `FP64/FP32` 6 位有效数字一致）全平台[解析与工程回归](STRUCTURAL.md#m13-verification)，覆盖 Taylor 杆、薄板侵彻、重力预压后桩土侧向加载与重启。

## M14 · 超弹性、泡沫、复合材料和脆性损伤（`v1.7.0`）

- [x] 接入有限变形橡胶实体与壳、压溃和低密度泡沫、正交裂缝脆性损伤，以及 1–16 层复合材料壳。
- [x] 支持显式与 M12 隐式求解、结构检查点 v6、dynain 和原尺度输出。新增[支座循环剪切](examples/m14_lrb_rubber.k)与[层合板冲击](examples/m14_cfrp_impact.k)算例。
- [x] AppleClang Release 18/18、M14 ASan/UBSan 与 Ubuntu `g++ 13.3 -Wall -Wextra -Wpedantic -Werror` 零告警通过，Windows MSVC 与 CUDA 12.1 由 CI 自动编译验证。[验证说明](STRUCTURAL.md#m14-history-and-verification)区分了有限体积模量与严格不可压解。

## M15 · 热力耦合与饱和土固结（`v1.9.0`）

- [x] 隐式热传导支持后向欧拉和 Crank–Nicolson，接入热膨胀、温度折减、塑性生热、对流与辐射。[受火钢柱](examples/m15_fire_column.k)在受热后压下、部分卸载并可计算残余模态。
- [x] 土骨架按有效应力更新，内力计入孔压。显式冲击每步更新孔压，[隐式固结](examples/m15_terzaghi_consolidation.k)在平衡迭代中联立位移和孔压。
- [x] 接入 CPU 与 CUDA、v6 检查点、VTU/PVD、d3plot 温度和两类时程。见[关键字和解析解对照](STRUCTURAL.md#m15-solid-multiphysics)。
- [ ] 在具备 CUDA 设备的环境实测 M15 全套后端对照，补充独立求解器对照。

## M16 · 桌面工作站与动态后端（`v2.0.0`）

- [x] 拆分 Windows / Linux CUDA 模块，加入[驱动探测、CPU 回退、内存估算与源码定位](STRUCTURAL.md#m16-portable-backend-and-inspection)。静态测试路径继续直接链接 GPU 后端。
- [x] [OpenExplicit Desktop](desktop/README.md) 支持串行队列、独立子进程、实时监测、控制命令、原尺度 VTU 预览、阶段串联、LS-DYNA 提取脚本和独立输入卡 SSH 计算。
- [x] [发布工作流](.github/workflows/release.yml) 生成 Windows x64、Linux x64、macOS arm64 安装包和便携包，汇总 SHA256 校验值。
- [x] 已完成 macOS 20/20 CTest、Ubuntu `g++ 13.3 -Werror` 动态插件零 CUDA 链接实测、前端 `npm run build` + 3/3 队列测试、Tauri v2 完整 `cargo test` 12/12 及实机打包原生 `OpenExplicit Desktop.app`（`17.50 MiB`，内置 CLI 可运行）；Windows/Linux/macOS 三端安装包由 `.github/workflows/release.yml` 自动构建并上传至 Release `v2.0.0`。

## M17 · Apple Silicon 原生 Metal 后端（`v2.1.0`）

- [x] [Metal 后端](STRUCTURAL.md#m17-apple-silicon-metal)使用系统框架、统一内存与运行时编译的着色器，支持 FP32 显式 Hex8 单点和八点积分、弹性、J2 及 K&C 材料，提供 Gather 和 Atomic 两种装配方式。
- [x] CLI 与[桌面工作站](desktop/README.md)识别 Apple GPU。指定 Metal 时检查精度与模型，`--backend auto` 可回退多线程 CPU。
- [x] [M17 测试](tests/test_m17_metal_gpu.cpp)加入 CPU 对照、平移、检查点续算、模型适用范围检查和十万单元基准。无设备时明确标记跳过实机计算。
- [ ] 在 Apple Silicon 实机上用 `OPENEXPLICIT_REQUIRE_METAL=1` 记录数值误差与耗时，按材料和装配方式报告 `ns/zone-cycle`。

## M18 · 多格式输入与求解前网格体检（`v2.2.0`）

- [x] 原生读取 [Abaqus 单步模型](STRUCTURAL.md#m18-mesh-import-and-cfl-diagnostics)与 [Gmsh ASCII 2.2 / 4.1](GMSH.md)，保留物理组与实例集合。Gmsh 使用 JSON 绑定分析条件。
- [x] `--mesh-quality` 给出翻转、形状、CFL 分布、前十个瓶颈及两档增质量预算对应的 DT2MS 建议。[桌面端](desktop/README.md)在初始 VTU 上按 EID 标红。
- [x] [回归测试](tests/test_m18_abaqus_gmsh_quality.cpp)核对静力挠度、前四阶频率、显式塑性响应、混合单元和增质量解析值。

## M19 · 弧长法、子循环与多物理场（`v2.3.0`）

- [x] [Crisfield 球面和柱面弧长法](STRUCTURAL.md#proportional-static-continuation)接入两种输入格式，用双杆失稳和三维塑性柱核验峰后路径与 v6 续算。
- [x] [CPU Gather 显式子循环](STRUCTURAL.md#explicit-cpu-multi-rate-stepping)支持实体网格分层，桌面端显示 CFL 比值。回归测试检查耗时、能量、动量和跨线程续算。
- [x] [CUDA 局部耦合](STRUCTURAL.md#explicit-cuda-coupling)在设备更新温度、塑性热和不排水孔压，扩散子步复用稀疏矩阵乘法。
- [x] [Case 09 九组对照](STRUCTURAL.md#m19-case-09-physical-audit)量化接触、速率效应、断裂能和厚度离散的影响，保留原始模型和容差。
- [ ] 用 CUDA 12.1 与 12.8 以及 NVIDIA 实机核验编译、耦合计算差异和传输耗时。取得 R12 有符号接触力时程后直接积分，并继续核对跨中挠度差异。

## M20 · 结果回放、曲线对账、参数扫描与 Python SDK（`v2.5.0`）

- [x] [桌面工作站](desktop/README.md)读取 SP / DP 的单文件与分卷结果，支持 1× 物理变形、侵蚀面过滤、归一化振型动画和色标截断披露。
- [x] 对齐 CSV、TSV 或原生 ASCII 时程，按对象叠加曲线与残差，计算[统一指标](STRUCTURAL.md#m20-post-processing-and-automation)并导出 CSV 和 SVG。
- [x] 从 LS-DYNA 与 Abaqus 的主文件参数生成最多 100 组一维或二维工况，接入预检与作业队列，自动输出 `doe_summary.csv`。
- [x] [pyopenexplicit](python/README.md)支持求解、批量运行、原生 d3plot 和 binout 读取，提供可选的 NPZ / HDF5 导出。标准库核心纳入 CTest。

## M21 · R12 实测回归与 Metal GPU v2（`v2.6.0`）

- [x] [五组 R12 参考数据与 Metal v2](STRUCTURAL.md#m21-r12-regression-and-metal-v2)分别覆盖 CPU FP64 结果回归，以及 Apple GPU 上的混合实体、CSCM、K&C 与 ConWep。

## M22 · 预载、抗震反应谱与 CUDA 子循环（`v2.8.0`）

- [x] [Abaqus 两步分析与频域求解](STRUCTURAL.md#m22-preload-damping-and-frequency-response)加入预载继承、Rayleigh 阻尼、SRSS / CQC、FRF 与 CUDA Gather 子循环。

## M23 · 工程工作站（`v3.0.0`）

- [x] [模板工作室](desktop/README.md)生成六类工程输入卡，自动检查关键字与网格质量。Rust 集成测试覆盖 24 个默认组合的写入、预检与求解。
- [x] [WebGL2 与 Canvas 2D](STRUCTURAL.md#m23-engineering-workstation)共享 1× 物理坐标、XYZ 剖切与色标披露，支持拾取、瓶颈高亮与 2× / 4× 透明 PNG。
