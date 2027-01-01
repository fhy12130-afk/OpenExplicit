# OpenExplicit Desktop 3.0.0

[中文主页](../README.md) · [English overview](../README.en.md) · [CLI and deck reference](../STRUCTURAL.md#m16-portable-backend-and-inspection)

M23 将结构、冲击、抗震和热力分析接入同一个工作站。[M0–M23 的 24 个里程碑](../ROADMAP.md)记录了求解器、输入格式和验证范围。[发布流程](../.github/workflows/release.yml)生成 Windows x64 MSI、macOS arm64 DMG 和 Linux x64 AppImage / DEB。

## 第一次运行

1. 安装对应平台的桌面包，或完整解压 Windows 便携包。界面默认中文，右上角可切换 EN 与明暗主题。设置保存在本机，队列仅保留在当前窗口。
2. 拖入 [LS-DYNA](../examples/m9_impact.k)（`.k`、`.key`、`.dyn`）、[Abaqus](../examples/m18_abaqus_cantilever.inp)（`.inp`）、[Gmsh](../examples/m18_gmsh_beam_v4.msh)（`.msh`）或包含模型的目录。扩展名不区分大小写。目录会递归导入并按路径排序，请移除只用于 `*INCLUDE` 的片段。
3. 展开支持和兼容忽略列表。阻塞项会禁止运行，点击可查看源文件中的原始行和上下文。修改输入后重新检查。预检不能保证求解收敛或所有引用有效。
4. 选 CPU、NVIDIA GPU、Apple GPU 或 SSH，再选精度、装配和输出。内存栏显示**本机**最近一次探测的可用量，黄色表示估算值超出预算。可手动刷新。隐式分解、接触和材料历史可能显著增加峰值。多个 GPU 的信息可在设置中查看，求解器使用首个可用设备。
5. 运行单个作业或启动队列。队列按顺序等待预检、跳过阻塞和失败项。暂停派发只影响后续作业。切换到实时监测可暂停当前求解。进度按累计步数或终止时间计算，ETA 为按运行进度外推的估计。
6. 每个作业写到系统文档目录下独立的 `OpenExplicit/Runs/oe-…` 目录，无法定位文档目录时使用应用本地数据目录。结果页可刷新、打开目录、启动 ParaView 或 LS-PrePost。外部程序在设置中指定，也可由 PATH 查找。浏览器预览可生成并下载输入卡，任务队列采用模拟数据。

## 模板工作室 / Template Studio

打开顶栏**模板工作室**。左侧切换模型与工况，右侧同步显示卡片、节点数、单元数和后端提示。长度用 m，时间用 s，温度用 K，标有 MPa 的输入会换算成 Pa。请在生成前核对材料、载荷方向、约束和网格。红色校验信息会指出无效输入。

| 模板 | 格式 | 主要选项 |
|---|---|---|
| RC 柱爆炸 / 轴压 | `.k` | CSCM 或 K&C，TNT 质量与距受载面的爆距，或顶端轴向行程。纯混凝土实体，未离散配筋 |
| 悬臂梁 / 箱梁 | `.k`、`.inp` | 实心或箱形截面，静力、模态或显式动力，集中力沿 Z 方向 |
| Taylor 铜杆 | `.k` | 四分之一圆截面，径向和轴向剖分，初速沿 −Z，端面法向受约束 |
| 铅芯橡胶支座 | `.k` | 铅芯尺寸、橡胶总厚、轴压及水平往复位移或剪力 |
| 受火柱 | `.k` | 四侧对流与辐射，气体温度、导热、膨胀系数与受火时长 |
| Riks 弧长追踪 | `.k`、`.inp` | Mises 双杆浅拱或 J2 软化柱，刚度、面积与最大步数 |

点击**生成并加入队列**，输入卡默认写到系统文档目录的 `OpenExplicit/Runs/Templates/<slug>-<timestamp>/`。选择其他目录时，也会在其中新建独立子目录。队列自动执行 `--check-deck` 和 `--mesh-quality` 并导出初始 VTU。核对预检结果后再启动求解。每次计算的输出目录与模板目录分开。

**Generate & Add to Queue** writes the displayed deck, queues it for both checks and opens its preflight panel. Backend badges describe the model's supported routes. The hardware picker reports devices detected locally. The concrete column supports CPU, CUDA and Metal v2 FP32. Review the [assumptions](../STRUCTURAL.md#m23-engineering-workstation) before changing loads or stiffness. The browser demo downloads a deck without running a solver.

## 三维视口 / WebGL2 and Canvas 2D

- 左键拖动旋转，滚轮缩放，右键或 Shift 加左键拖动平移。Home 复位，ISO、XY、XZ 和 YZ 切换标准视角。切换**线框**可查看网格边界。
- 选择 X、Y 或 Z，拖动**剖切位置**滑块。比例按该轴上包围盒的最小值到最大值计算。勾选**反向**保留另一侧。实体截面按原单元赋值，梁和壳只裁切可见部分。点击后读取 EID 和当前场值。
- 手动输入 Min 或 Max 时，画布和导出图都会显示 `Clamped [min, max] · True data [lo, hi]`。无效区间会提示并恢复全场映射。只有归一化振型允许视觉缩放。
- 点击**导出 PNG** 下的 **2×** 或 **4×**，选择保存位置。透明背景上重新绘制当前视角、坐标轴、物理量、单位、刻度、截断说明和比例标记。该倍数只改变图像分辨率。

The GPU viewport is independent of the simulation backend. It uses native WebGL2 with two-sided diffuse shading, a depth buffer and color-ID picking. Use the **2D** switch for the depth-sorted Canvas renderer. A missing or lost GL context also selects 2D. Clip planes and PNG legends are shared. When more than 250,000 solids are present, Desktop warns that slicing clips the surface only.

## 结果回放 / Timeline and modes

在**预检与配置**勾选 `d3plot`，运行 [冲击算例](../examples/m9_impact.k)。在**结果与预览**选择根文件或任一分卷，拖动进度条查看时间，选择 0.25× 至 2× 调节播放速度。求解过程中点击刷新可重新索引已写完的帧。点击单元读数，取消“仅存活”可查看被侵蚀的单元。手动设置色标下限或上限时，`Clamped` 和 `True data` 同时显示，重置为自动即可恢复全范围。

运行 [悬臂梁模态算例](../examples/m12_modal.k)，选择 `d3eigv`。进度条选择阶次，播放键让该阶振型正弦往复。振幅默认设为初始包围盒对角线 D 的 5%。振型颜色表示原始振型幅值，显示缩放不改变数值。保留同目录的 `eigout.csv` 可区分频率和屈曲因子。

Select a root or numbered volume to inspect the whole family. The camera stays fixed on the reference box during playback. Speed controls presentation cadence. The timestamp follows the displayed frame. Only the normalized mode player offers visual amplification. Transient frames and VTU use true 1× positions. The color controls apply to both readers. Manual limits always disclose the unclipped data range, including hidden cells and unsampled data. See [field conventions and limits](../STRUCTURAL.md#m20-post-processing-and-automation).

## 曲线对账 / Curve Compare

运行时选择 CSV 或 ASCII 输出。第五个标签页默认优先读取当前作业的 `glstat.csv`。分别选择 A、B 文件、Y 列和对象，检查单位、接触面和符号约定，再打开残差曲线。对账 CSV 第一行数据附带全部指标，其余行保留对齐的 A、B 和差值。SVG 导出当前选择的曲线和指标。

Use **Browse** for an external reference. The readers recognize generic numeric CSV/TSV, OpenExplicit tables and LS-DYNA ASCII `glstat`, `spcforc`, `rcforc` and `nodout`. Solid blue is A, dashed amber is B, and green is A − B. Both the chart and metrics use A's samples inside the common interval. The [metric definitions](../STRUCTURAL.md#comparable-histories) explain interpolation, signed extrema and integrals. No automatic unit conversion is performed.

## DOE 参数扫描 / DOE sweep

选择含数值参数的 `.k` 或 `.inp` 主文件，点击顶栏 **DOE 扫描**。按行号确认参数，输入数值列表或等距起点、终点和点数。可以添加第二个轴。核对组合数后选择新目录并点击**生成并加入队列**。主文件保持原样。生成的独立工况沿用当前配置并依次预检。**运行队列**会派发队列中所有就绪作业，包括仍在队中的原模型。

Choose one or two main-deck parameters, up to 100 combinations. Include trees stay in place. Use a local backend for models with includes. Each `case_001_…` folder holds a generated deck. Solver output still goes to its usual isolated run directory. Keep the sweep jobs in the queue until they finish. Desktop writes `doe_summary.csv` in the sweep root with parameters, status, backend, precision, duration, final step, time, energy, erosion count and paths. Failed, blocked and stopped cases remain visible. Reopen the dialog to export a completed group again.

## 网格质量与 CFL 体检 / Mesh Quality & CFL

在 **预检与配置** 中点击 **网格质量与 CFL 体检**，无需先求解。Gmsh ASCII 2.2 和 4.1 原始网格按参考钢材估算。要使用实际材料并启用求解，请在右侧选择 [Gmsh JSON](../examples/m18_gmsh_beam_config.json)。设置或清除配置会重新预检并清空旧报告。程序只读取明确指定的配置。SSH、d3dump 和 dynain 串联仍限 LS-DYNA。

翻转或退化单元会触发红色警告。请先修复网格，再参考步长和增重建议。点击 **在 3D 中高亮标红** 可查看前十个瓶颈，点击表格行可单独标记该 EID。标红单元允许透过外表面显示，坐标始终为 1×。

**Preflight & config** runs `--mesh-quality` with the same optional [Gmsh configuration](../GMSH.md) as the solve. The report compares the minimum and median positive CFL steps and flags scaled Jacobians below 0.2 and edge aspect ratios above 10. Each DT2MS card estimates the speedup for 1% or 5% added mass. It displays the negative target step for LS-DYNA. These estimates do not change the deck or job settings. Recheck and inspect again after editing a file.

**Highlight in 3D** opens the temporary initial VTU. The viewer retains every side of the selected cells during sampling. WebGL2 reserves a foreground depth range for these red cells. Canvas draws them last. Both obey the active section plane. Select a row to locate just one EID. Browser demo mode cannot run the inspector.

## 显式多步长子循环 / Multi-rate subcycling

在 **预检与配置** 中选择 CPU 或 NVIDIA GPU（CUDA）和 Gather，显式实体网格可选关闭、2×、4×、8× 或 16×。体检发现 CFL 中位数与最小值之比 ≥ 2 时显示比值，仍由你决定是否开启。切到 Metal、SSH、Atomic 或启用后模态分析时会清空该选项。含接触、CBIS、梁壳、隐式或耦合的模型请关闭子循环，CPU 会回退到单步长，CUDA 会报错。实际分层数和节省比例见运行目录的 `summary.json`。

The optional selector sends `--subcycle N` to the local CPU or CUDA Gather solver for explicit solid meshes. CUDA rejects unsupported models. A CFL badge is a hint about mesh grading. The solver may use smaller ratios for stability, shared nodes and output synchronization. Inspect [scope and timing](../STRUCTURAL.md) before comparing runs. A deck with `*STATIC, RIKS` or NSOLVR 6/9 selects arc length automatically.

## Apple GPU (Metal · FP32)

在 Apple Silicon 上，选中 **Apple GPU (Metal · FP32)** 后精度锁定为 FP32。顶栏的共享显存数值表示 Metal 建议工作集大小，CPU 与 GPU 共用系统内存。预检会同时对照可用内存和建议工作集。Metal v2 可运行 Hex8、Tet4 和 Wedge6 混合显式模型，支持 CSCM 和 ConWep。含壳、梁、接触或隐式分析的模型请选 CPU。若选项未出现，请在设置中检查求解器路径，并刷新硬件。

The workbench reads `--detect-hardware --json` from the selected sidecar. Choosing Apple GPU sends `--backend metal --prec fp32`. The badge shows Metal’s recommended working set. The GPU shares the system RAM shown in preflight. Use CPU for FP64, shells, beams, contact and implicit analyses. An unsupported deck selected for Metal produces a solver diagnostic in the console.

## Controls, files and restart

The Tauri host starts the separate `openexplicit` executable in each run directory. It searches the configured override, bundled resources, the host executable's directory and finally PATH. Stdout and stderr are drained concurrently. Complete `--ipc-jsonl -` stderr records feed synchronized uPlot charts for KE, IE, total energy, dt, eroded solids and ns per element-cycle. The console retains up to 3,000 recent lines. Each chart retains up to 4,096 samples with older history thinned. Save database outputs for quantitative work.

| Control | Result at the next solver poll |
|---|---|
| Pause / Resume | Posts `pause` or `resume`. The pause state follows the solver acknowledgment. |
| sw1 | Saves `openexplicit_sw1.bin`. Resume with matching input, precision and a later cumulative target. |
| sw2 | Requests a true-scale frame on the configured streams. With VTU selected, the final state later replaces `last.vtu`. The PVD series retains its frames. |
| sw3 | LS-DYNA inputs export a continuation deck and state under `openexplicit_sw3/`. Abaqus and Gmsh inputs export a standalone dynain snapshot. |
| Graceful stop | Posts `stop` and lets the solver flush its final outputs. Force quit is local only and may lose unwritten data. |

Each command is published by a same-directory rename. A pending token must be claimed before the next can be posted. The host reserves a single run slot for local, remote and LS-DYNA extraction jobs. A child that returns an error or dies is recorded as a failed job.

Advanced settings select a cumulative step count or an end time in seconds, the implicit linear solver, post-modal mode count, checkpoint and prior `dynain`. Select any combination of d3plot volumes, binout0000, ASCII histories, binary VTU/PVD, CSV histories and dynain. Modal runs also produce eigout and d3eigv families. Keep `summary.json` for the actual backend and timing.

**Chain next stage** creates a separate keyword file with the base deck followed by a `dynain` include. A new stage starts at time zero. Review inherited loads, constraints and transferred histories before running it. For an unedited Desktop wrapper, later stages reuse the original base with the newest state. Use a checkpoint to continue the same integration clock and internal solver state.

### 1× mesh preview

Select an OpenExplicit `.vtu` frame. Drag to orbit, scroll to zoom, click to inspect an element and reset the camera with Home. The [Rust reader](src-tauri/src/vtu_preview.rs) reads the writer's uncompressed little-endian appended arrays with UInt64 lengths. `Points` already contains `X0 + u`. The camera uses one scale for all three axes. It never reapplies or amplifies displacement.

The preview removes shared solid faces and exposes live/dead interfaces when filtering eroded cells. It keeps shell edges, beams and points. Colors show cell von Mises stress, damage or equivalent plastic strain, or the mean nodal displacement magnitude on each face. Legend extrema cover the original arrays including eroded cells. WebGL2 requests 150,000 logical faces, lines or points. Canvas 2D defaults to 18,000. Sampling precedes splitting the quads and hiding their diagonals. The counter identifies a sampled frame. Small features can be missed. Open the full PVD in ParaView for detailed inspection, other VTU encodings or individual frames over 1 GiB.

### Import an LS-DYNA dump

`d3dump` is a private version-locked LS-DYNA memory dump. The wizard requires the original model, an appropriate springback part-set ID and a licensed matching LS-DYNA build to run the bridge. OpenExplicit does not decode the dump.

- For a small restart the script passes `r=d3dump…`. Keep the original processor count and matching memory settings. A full MPP restart passes `n=d3full…` and includes the full model and `*STRESS_INITIALIZATION`. See the [Ansys restart guide](https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/lsdyna_imp_an/lsdi_restart_d3dump.html).
- The wizard requests one restart cycle with `NCYCLE=1` on the execution line and `*INTERFACE_SPRINGBACK_LSDYNA` in `extract.k`. See the [R12 execution options](https://lsdyna.ansys.com/wp-content/uploads/2025/02/LS-DYNA_Manual_Volume_I_R12.pdf#page=375) and [Ansys springback restart example](https://lsdyna.ansys.com/when-i-used-the-seamless-method-to-do-both-forming/).
- Use **Export script** for MPI launchers or site-specific memory, rank and license settings. Review `extract.sh` or `extract.cmd`, run it on that system and import `next-stage.k` after it writes ASCII `dynain`. **Extract and queue** runs the selected executable directly, checks for a nonempty file and submits the new deck for preflight. Review `extraction.log`, material history counts, node IDs and time before relying on a transfer. A restart cycle advances state. Some models require editing the base deck or springback cards for the installed release.

### Remote SSH

Supply an OpenSSH alias or `user@host` with working noninteractive authentication and a known host key. The host needs a POSIX shell and `openexplicit` on its noninteractive PATH. SSH mode streams a single self-contained `.k` to a new private `~/oe-…` directory, requests the GPU backend and streams JSONL and logs back. Local checkpoints, separate dynain paths and `*INCLUDE` trees are rejected. Hardware readings remain local. Set the required output formats before launch. On completion SCP copies the results tree, including solver defaults and sense-switch files, into the local run directory. Remote files remain for recovery. Check the host after a connection loss before restarting a job.

## Build from source

The Rust suite requires Node and a real CLI for all 24 Template Studio variants. Build the CLI in `build/` or `build/Release/`, stage it under `src-tauri/resources/` or set `OPENEXPLICIT_TEST_CLI` to its absolute path.

Use Node 22.13+ in the 22.x line, npm, current stable Rust, CMake 3.24+, C++17 and the [Tauri v2 platform prerequisites](https://v2.tauri.app/start/prerequisites/). Run from the repository root on macOS or Linux. On macOS the sidecar includes Metal by default. Set `-DOPENEXPLICIT_ENABLE_METAL=OFF` for a build without it.

```sh
cmake -S . -B build_portable -DCMAKE_BUILD_TYPE=Release -DOPENEXPLICIT_DYNAMIC_CUDA_PLUGIN=ON
cmake --build build_portable --target test_m16_hardware_plugin test_m18_abaqus_gmsh_quality --parallel 4
ctest --test-dir build_portable -R 'test_m(16|18)_' --output-on-failure
cp build_portable/openexplicit desktop/src-tauri/resources/
if test -f build_portable/libopenexplicit_cuda.so; then
  cp build_portable/libopenexplicit_cuda.so desktop/src-tauri/resources/
fi
cd desktop
npm install
npm test
npm run build
cd src-tauri
OPENEXPLICIT_TEST_CLI="$PWD/resources/openexplicit" cargo test
cd ..
npm run tauri -- build --no-bundle
```

On clean Windows hosts, install WebView2 and the x64 Visual C++ Redistributable for the portable binaries. The CLI targets the [UTF-8 process code page](https://learn.microsoft.com/en-us/windows/apps/design/globalizing/use-utf8-code-page) for international paths on Windows 10 version 1903 and newer. Use UTF-8 for deck text.

Windows PowerShell uses the Release configuration. Run the same npm and cargo steps after staging.

```powershell
cmake -S . -B build_portable -DOPENEXPLICIT_DYNAMIC_CUDA_PLUGIN=ON
cmake --build build_portable --config Release --target test_m16_hardware_plugin test_m18_abaqus_gmsh_quality --parallel 4
ctest --test-dir build_portable -C Release -R 'test_m(16|18)_' --output-on-failure
Copy-Item build_portable/Release/openexplicit.exe desktop/src-tauri/resources/
if (Test-Path build_portable/Release/openexplicit_cuda.dll) {
    Copy-Item build_portable/Release/openexplicit_cuda.dll desktop/src-tauri/resources/
}
Set-Location desktop
$env:OPENEXPLICIT_TEST_CLI = (Resolve-Path src-tauri/resources/openexplicit.exe).Path
```

Use `-DOPENEXPLICIT_ENABLE_CUDA=OFF` to skip the toolkit or specify an explicit CUDA architecture on build machines without a GPU. Stage only matching CLI and plugin builds. `npm run tauri -- dev` starts the native workbench. `npm run dev` starts the browser fixture. Replace `--no-bundle` with `--bundles app`, `--bundles dmg`, `--bundles msi` or `--bundles deb,appimage` on the corresponding OS. Regenerate icons with `python3 desktop/generate_icons.py` from the repository root.

The [release workflow](../.github/workflows/release.yml) runs on a `vX.Y.Z` tag or a manually selected existing tag. It stages matching binaries, checks CLI dependencies, builds native packages and publishes SHA256SUMS.txt with the assets. On a fresh checkout without a lockfile the workflow resolves npm metadata before running `npm ci`. The desktop dependencies require registry access or a populated cache. The C++ CPU build remains independent of npm and Rust.
