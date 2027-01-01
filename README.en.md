<div align="center">

# OpenExplicit

**Zero-dependency open-source implicit, explicit, multiphysics & spectral finite element solver and engineering workstation**<br/>
**Run verified nonlinear structural simulations on whatever compute you have — NVIDIA GPUs, Apple Silicon, or any multi-core CPU, free from license lock-in**

[简体中文](README.md) · [Download v3.0.0](https://github.com/fhy12130-afk/OpenExplicit/releases/tag/v3.0.0) · [Desktop Guide](desktop/README.md) · [Python SDK](python/README.md) · [Solver & Deck Spec](STRUCTURAL.md) · [Roadmap](ROADMAP.md) · [Changelog](CHANGELOG.md)

[![License: MIT](https://img.shields.io/badge/License-MIT-crimson.svg)](LICENSE)
[![Release](https://img.shields.io/badge/Release-v3.0.0-0ea5e9)](https://github.com/fhy12130-afk/OpenExplicit/releases/tag/v3.0.0)
![Standard](https://img.shields.io/badge/Standard-C%2B%2B17%20%7C%20CUDA%2017%20%7C%20Metal-2563eb)
![Zero Dependencies](https://img.shields.io/badge/Dependencies-Zero-059669)
![Platforms](https://img.shields.io/badge/Platforms-Windows%20%7C%20macOS%20%7C%20Linux-7c3aed)
[![CI](https://github.com/fhy12130-afk/OpenExplicit/actions/workflows/ci.yml/badge.svg)](https://github.com/fhy12130-afk/OpenExplicit/actions/workflows/ci.yml)

</div>

---

## 1. Overview & Capabilities (v3.0.0)

**OpenExplicit** is a self-contained, zero-dependency C++17 / CUDA 17 / Metal finite element platform spanning [24 completed milestones (M0–M23)](ROADMAP.md). Built for impact, blast, seismic, geotechnical, and thermal–structural engineering, it ships as a **portable native CLI solver**, a **cross-platform Tauri v2 workstation (OpenExplicit Desktop v3.0)**, and a **pure-stdlib Python SDK (`pyopenexplicit`)**.

| Area | Shipped in OpenExplicit v3.0.0 |
|---|---|
| **Compute Backends** | **Multi-thread CPU** (zero-dep C++17 thread pool, `0.0` bit-exact Gather across thread counts) · **NVIDIA CUDA GPU** (device-resident explicit mechanics, 3D contact, multiphysics, multi-rate subcycling, implicit PCG, dynamic plugin `openexplicit_cuda.{dll,so}`) · **Apple Silicon Metal GPU v2** (zero-copy unified-memory FP32 for mixed solids, CSCM, ConWep, NRBC; no external GPU SDK needed) |
| **Input Formats** | **LS-DYNA** (`.k`/`.key`/`.dyn` + `dynain`, recursive `*INCLUDE`, `*PARAMETER_EXPRESSION`, fail-closed `--check-deck`) · **Abaqus** (`.inp` single- & two-step chaining, assemblies, hyperelasticity, contact, thermal, Riks) · **Gmsh** (ASCII v2.2/v4.1 `.msh` + [JSON config](GMSH.md)) |
| **Analysis Types** | Explicit dynamics (with CPU/CUDA **2×–16× multi-rate CFL subcycling**) · Implicit statics & dynamics (Newton/BFGS, Newmark/HHT, sparse $LDL^T$+AMD & 2-level PCG) · **Crisfield Riks arc-length** continuation · Modal & linear buckling (Lanczos) · In-memory implicit↔explicit switching · **Response Spectrum Analysis (SRSS + CQC Der Kiureghian)** · **Rayleigh damping** · **Steady-state Harmonic FRF** |
| **Elements & Physics** | Solids (`Hex8` 1/2, `Tet4` 10/13 anti-locking nodal pressure, `Wedge6` 15) · Shells (`Quad4`/`Tri3` + 1–16 ply `*PART_COMPOSITE`) · Beams/trusses/tension-only cables (4-fiber Hughes–Liu beams + immersed `CBIS`) · Discrete springs/dampers/masses · 6-DOF quaternion rigid bodies & `CNRB` · 3D spatial-hash general/self/eroding/tied contact · **Thermal conduction / thermal stress / plastic heating** · **Saturated-soil Biot $u$–$p$** · ConWep blast & NRBC absorbing boundaries |
| **Materials & EOS** | Elastic, mixed-hardening J2 (`*MAT_003/024`), K&C concrete (`*MAT_072R3`), CSCM concrete (`*MAT_159`), Johnson–Cook (`*MAT_015`) + decoupled `*EOS` (Linear Polynomial, Grüneisen, Tabulated Compaction), 4 geotech laws (`*MAT_005/173/193/025`), Mooney–Rivlin & Ogden hyperelasticity (`*MAT_027/077_O`), crushable/low-density foams (`*MAT_063/057`), composite plies (`*MAT_054/055`), brittle damage (`*MAT_096`), 10-criterion erosion |
| **Outputs & Interop** | Native SP/DP multi-volume **`d3plot` / `d3eigv`** · LSDA **`binout`** · 8 LS-DYNA ASCII & CSV databases · Two-way **`dynain`** & dynamic restart bundles (verified `Normal termination` in double-precision LS-DYNA R12) · Binary `1×` **VTU / PVD** · JSONL telemetry & `sw1/sw2/sw3/pause/stop` live controls |
| **Workstation & SDK** | **OpenExplicit Desktop v3.0** (zero-dep native **WebGL2 GPU 3D viewport**, XYZ solid cross-section slicing, strict `1×` true deformation, transparent colorbar clamping, 2×/4× transparent PNG export, **6-template parametric studio**, `d3plot`/`d3eigv` playback, dual-solver Curve Compare RMSE, `*PARAMETER` DOE sweep, CFL 3D bottleneck highlighting, SSH remote execution) · **`pyopenexplicit`** Python SDK |

> **Scope & Integrity Guarantees**: OpenExplicit targets pure-Lagrangian structural, impact, surface-blast (ConWep), implicit, seismic, and solid multiphysics problems; it **does not** implement multi-material ALE / Eulerian fluid FSI. `--check-deck` fails closed (exit code `2`) on any unsupported physics keyword with exact file/line diagnostics. Physical frames always render at **true `1×` physical coordinates** (`X0 + 1.0 * u`), and manual colorbar clamping always discloses the true unclipped field extrema.

---

## 2. Download & Install (v3.0.0)

Grab prebuilt installers and portable bundles from the [**OpenExplicit v3.0.0 Release**](https://github.com/fhy12130-afk/OpenExplicit/releases/tag/v3.0.0) and verify against `SHA256SUMS.txt`:

| Platform | Desktop Installer | CLI / Portable Archive | GPU Acceleration |
|---|---|---|---|
| **Windows x64** | `OpenExplicit-v3.0.0-windows-x64.msi` | `OpenExplicit-v3.0.0-windows-x64-portable.zip` | `openexplicit_cuda.dll` (CUDA 12.8 static runtime, `sm_75/80/86/89/120+`) |
| **macOS Apple Silicon** | `OpenExplicit-v3.0.0-macos-arm64.dmg` | `OpenExplicit-v3.0.0-macos-arm64-cli.tar.gz` | Built-in native **Metal GPU v2** (M1–M5 out of the box, no SDK required) |
| **Linux x64** | `OpenExplicit-v3.0.0-linux-x64.AppImage` · `.deb` | `OpenExplicit-v3.0.0-linux-x64-cli.tar.gz` | `libopenexplicit_cuda.so` (CUDA 12.8 static runtime, driver-only host) |

- **Python SDK** (Python ≥ 3.9, zero mandatory third-party deps, optional `[hdf5]`):
  ```sh
  python3 -m pip install ./python          # Core stdlib SDK (runner, D3Plot, Binout, metrics)
  python3 -m pip install "./python[hdf5]"  # Optional NumPy / HDF5 export
  ```

---

## 3. OpenExplicit Desktop v3.0 Engineering Workstation

[OpenExplicit Desktop v3.0](desktop/README.md) (Tauri v2 + React, bilingual EN/ZH, dark/light themes) unifies model creation, preflight checks, live monitoring, GPU 3D post-processing, and quantitative curve comparison:

- **Interactive Template Studio**: 6 parametric generators producing `--check-deck`-verified decks on demand — ① RC Column Blast/Pushdown (CSCM/K&C solid column runnable on Metal v2, CUDA, and CPU), ② Cantilever / Box-Girder (`.k` or `.inp`, static/modal/explicit), ③ Taylor Rod Impact, ④ Lead-Rubber Bearing (LRB), ⑤ Fire-Exposed Thermal Column, and ⑥ Mises Arch / Softening Column (Riks). One click saves an isolated deck and queues automatic preflight + mesh quality checks.
- **Fail-Closed Preflight & CFL Mesh Diagnostics**: Drop `.k`, `.inp`, `.msh`, or entire folders; click red blockers to inspect source lines; run `--mesh-quality` (`11 ms` on 100k Hex8) to flag inverted elements, rank Top-10 CFL bottlenecks, estimate 1%/5% added-mass `DT2MS`, and highlight bottlenecks in red inside the 3D viewport.
- **Zero-Dependency WebGL2 GPU 3D Viewport**: Renders 150k+ triangles with hardware depth buffering, two-sided lighting, wireframe overlay, and FBO color-ID element picking. Includes **interactive XYZ clip-plane slicing with true solid cross-section caps**, **strict `1×` true deformation** (visual amplification is restricted exclusively to normalized `d3eigv` modes), transparent colorbar clamp disclosure, **2× / 4× transparent-background publication PNG export**, and automatic Canvas 2D fallback.
- **End-to-End Post-Processing & Automation**: Real-time `uPlot` telemetry & sense switches · multi-volume `d3plot`/`d3eigv` player · **Curve Compare** (Peak, RMSE, NRMSE, impulse error + CSV/SVG export) · **`*PARAMETER` 1D/2D DOE sweeps** (up to 100 cases with automatic `doe_summary.csv`) · SSH remote execution & LS-DYNA `d3dump` 1-cycle bridge wizard.

---

## 4. Architecture

```mermaid
flowchart TD
    Studio["Template Studio (6 parametric generators)"] --> Deck
    Gen["12-case blind matrix generator<br/>tools/gen_v1_validation_matrix.py"] --> IO
    Deck[".k + dynain / .inp / .msh"] --> IO["Preflight · Mesh Quality · Parsing<br/>src/io"]
    IO --> Core["Shared Mechanics Core (Solids · Shells · Beams/Cables · Rigids · Contact · Loads)<br/>src/common"]
    Core --> CPU["C++17 ThreadPool<br/>FP64 / FP32 · Subcycling"]
    Core --> CUDA["CUDA 17 Dynamic Plugin<br/>FP64 / FP32 · Subcycling · PCG"]
    Core --> Metal["Apple Metal GPU v2<br/>Mixed Solids · CSCM · ConWep · NRBC"]
    Core --> Implicit["Implicit Statics/Dynamics · Riks · Lanczos Modal/Buckling<br/>Response Spectrum (SRSS/CQC) · Rayleigh · FRF<br/>src/implicit"]
    Core <--> Multi["Thermal Conduction/Stress · Biot u–p<br/>src/multiphysics"]
    Multi --> Implicit
    CPU --> Out["d3plot · d3eigv · binout · ASCII/CSV<br/>VTU/PVD (1×) · dynain · Dynamic Restart · JSONL"]
    CUDA --> Out
    Metal --> Out
    Implicit --> Out
    Out --> View["Desktop v3.0 (WebGL2 · XYZ Slicing · PNG · Curve Compare · DOE)"]
    Out --> Py["pyopenexplicit Python SDK (D3Plot · Binout · NPZ/HDF5)"]
```

---

## 5. Verification Against LS-DYNA R12 & Analytical Benchmarks

All reference numbers below come directly from actual double- or single-precision LS-DYNA R12 runs or closed-form analytical solutions, with zero post-hoc tuning and transparent disclosure of known differences (see [STRUCTURAL.md](STRUCTURAL.md)).

### 1. M13–M15 Five-Case Double-Precision LS-DYNA R12 Gold Regression ([data](tests/data/r12_m13_m15_refs.json))

Reference runs executed on `ANSYS v221 lsdyna_mpp_dp_msmpi.exe` (2-rank MPP, all 5 `Normal termination`); OpenExplicit CPU FP64 passes **12/12 primary checks within ≤ 1.51%**:

| Case | Physics | Primary Metrics | Measured R12 | OpenExplicit FP64 | Relative Error |
|---|---|---|---:|---:|---:|
| [Taylor rod](examples/m13_taylor_jc.k) | `*MAT_015` JC + `*EOS_GRUNEISEN` (190 m/s) | Final $L/L_0$ · Final IE (J) | `0.670256` · `39.696` | `0.660162` · `40.110` | **`1.506%`** · **`1.044%`** |
| [Pile–soil SSI](examples/m13_geotech_ssi.k) | `*MAT_173` Mohr–Coulomb + implicit→explicit | Peak `ux` (mm) · Final KE (J) | `5.16733` · `16.525` | `5.13502` · `16.192` | **`0.625%`** · **`2.010%`** |
| [LRB isolator](examples/m14_lrb_rubber.k) | `*MAT_027` + `*MAT_077_O` + `*MAT_024` | Final IE (J) · Ext. Work (J) | `377.536` · `377.560` | `377.697` · `377.697` | **`0.0427%`** · **`0.0362%`** |
| [CFRP impact](examples/m14_cfrp_impact.k) | 4-ply `*PART_COMPOSITE` `*MAT_054` (150 m/s) | Striker `vz` (m/s) · `dz` (mm) | `−143.342` · `−17.435` | `−145.180` · `−17.592` | **`1.282%`** · **`0.905%`** |
| [Thermal bar](examples/m15_thermal_bar.k) | Two-way conduction + expansion (300→400 K) | Min $T$ (K) · End `dz` (mm) | `300.2034` · `0.601401` | `300.2036` · `0.601402` | **`0.00008%`** · **`0.00023%`** |

### 2. Implicit, Modal, Buckling, Arc-Length, Abaqus & Spectral Verification (M12 / M19 / M22)

| Verification Suite | Reference | Measured Result |
|---|---|---|
| **M12 Cantilever static / 10 modes / 4 buckling modes** | Double-precision LS-DYNA R12 | Static `-2.75506 vs -2.755058 mm` · 10 modes **`≤ 0.000023%`** · 4 buckling modes **`≤ 0.088%`** |
| **M11 Mixed 5-domain dynamic restart into R12** | Double-precision LS-DYNA R12 | Exported stage reaches `Normal termination` in R12; KE handoff `149.788 → 149.788 J` (**`0.00%`**) |
| **M15 Heat conduction / 1D Terzaghi consolidation** | Analytical closed form | Conduction **`0.079%`**; Terzaghi settlement **`≤ 0.45%`** |
| **M19 Crisfield Riks arc-length** | Analytical / 3D softening column | Mises snap-through **`0.050%`**; 82 post-peak steps on 3D column, residual `2.31×10⁻¹⁰` |
| **M22 Abaqus hyperelasticity / prestressed modes** | Analytical / prestress theory | Neo-Hookean / Mooney–Rivlin / Ogden uniaxial **`2.22×10⁻¹⁶`**; comp./free/tens. $f_1$: `28.51 / 32.71 / 36.42 Hz` |
| **M22 Rayleigh damping / Response Spectrum / FRF** | Analytical / direct complex LU | Explicit/Newmark log-decrement **`0.0071% / 0.00084%`**; close-mode CQC $\rho_{12}=0.962217$; modal vs direct FRF max diff **`1.81×10⁻¹⁶ m`** |

### 3. M10 12-Case Cross-Domain Blind Matrix ([SCNet R12 reference](tests/data/scnet_r12_12cases.json))

Unchanged decks run with Gather assembly on 4-thread CPU and NVIDIA RTX 4080 CUDA against 16-core SMP LS-DYNA `R12.1-190`:

| ID | Case | Observable | SCNet R12 | CPU FP64 | CUDA FP64 | CUDA FP32 |
|---|---|---|---:|---:|---:|---:|
| 01 | Elastic wave, NRB | ME peak → end (J) | `0.2528 → 0.0099` | `0.2534 → 0.0194` | `0.2534 → 0.0194` | `0.2534 → 0.0194` |
| 02 | Cyclic J2, 8-pt Hex8 | Fy min/max (kN), IE (J) | `−518.35 / +530.89, 4288.7` | `−518.36 / +531.04, 4288.7` | `−518.36 / +531.04, 4288.7` | `−518.36 / +531.04, 4288.7` |
| 03 | Tet4 `ELFORM=13` cantilever | Fx end (kN), IE (J) | `−48.057, 454.59` | `−48.176, 454.58` | `−48.176, 454.58` | `−48.176, 454.58` |
| 04 | Merged L-shaped gyro | KE end (J) | `18.6361` | `18.3167` | `18.3167` | `18.3167` |
| 05 | Steel slab, ConWep BLAST 1 | uz min (mm), IE (kJ) | `−66.37, 64.34` | `−65.87, 61.47` | `−65.87, 61.47` | `−65.87, 61.47` |
| 06 | RC column, ConWep BLAST 2 | uz min (mm), IE (J) | `−5.316, 1401.2` | `−4.612, 1354.4` | `−4.664, 1352.5` | `−4.530, 1358.0` |
| 07 | Cratered column pushdown | P peak (kN), rebar (kN) | `771.52, 337.5` | `830.80, 329.44` | `830.80, 329.44` | `830.84, 329.63` |
| 08 | Prestressed box girder | Fz end (kN), IE (J) | `317.23, 2355.0` | `329.32, 2412.8` | `329.32, 2412.8` | `329.32, 2412.8` |
| 09 | RC beam drop hammer | uz min (mm), Fz peak (kN) | `−9.029, 653.96` | `−6.615, 526.28` | `−6.639, 526.28` | `−6.634, 526.28` |
| 10 | Tube crush & `dynain` | Fz peak (kN), IE (J) | `389.22, 5049.9` | `362.21, 5267.0` | `361.02, 4726.5` | `362.08, 4581.4` |
| 11 | Isolated portal frame | ux₁ max (mm), Fx peak (kN) | `45.248, 136.71` | `45.319, 136.67` | `45.319, 136.67` | `45.319, 136.67` |
| 12 | Projectile & eroding slab | KE peak → end (J) | `2219.8 → 819.96` | `2119.5 → 143.89` | `2119.5 → 143.89` | `2119.5 → 143.79` |

> **Disclosed Limits**: In Case 09 ([M19 9-variant audit](STRUCTURAL.md#m19-case-09-physical-audit)), setting `SOFT=0` brings peak force to `653.90 vs 653.96 kN` while leaving a `2.31 mm` midspan deflection gap; Case 10 exhibits buckling bifurcation sensitivity; Case 12 interior exposed-face contact behavior is documented in the [M11 audit](STRUCTURAL.md#m11-impact-audit).

<details>
<summary><b>Expand M1–M3d Continuum, K&C Concrete, Rebar & RC Column Verification Table</b></summary>

| Verification Case | LS-DYNA R12 Reference | OpenExplicit (CPU / CUDA) | Difference |
| :--- | :---: | :---: | :---: |
| **M1 Linear Elastic Bar** (`5,000` Hex8, $\delta=1\text{ mm}$) | `1201.081 kN` (`600.376 J`) | **`1201.082 kN`** (`600.376 J`) | **`0.00006%`** |
| **M2 Mixed-Hardening J2 Bar** (`5,000` Hex8, $\beta=0.5$) | `961.602 kN` (`0.152215 mm`) | **`961.644 kN`** (`0.152217 mm`) | **`0.0042%`** |
| **M3a K&C Uniaxial Compression** (`10 mm` cube, $-0.6\%$) | `-40.349 MPa` · $\delta=1.8559$ | **`-40.455 MPa`** · $\delta=$ **`1.8536`** | **`0.26%` / `0.12%`** |
| **M3a K&C Uniaxial Tension** (`10 mm` cube, $+0.25\%$) | `+3.528 MPa` → `0.000` | **`+3.543 MPa`** → **`0.000 MPa`** | **`0.42%`** |
| **M3a K&C Hydrostatic Compaction EOS** ($e_v=-0.09494$) | `567.282 MPa` | **`567.248 MPa`** ($K_u = 30.83\text{ GPa}$) | **`0.006%`** |
| **M3a K&C 10 MPa Triaxial Compression** ($-1.0\%$) | `-94.627 MPa` | **`-94.715 MPa`** | **`0.093%`** |
| **M3b $\phi 16$ Cantilever Large Plastic Bending** | `354.90 N·m` · `1807.1 N` | **`355.11 N·m`** · **`1839.5 N`** | **`0.06%` / `1.79%`** |
| **M3d Damaged RC Columns (`intact / pre_damaged / crater`)** | Rebar `341.3 / 341.5 / 337.5 kN` | **`338.9 / 339.5 / 329.6 kN`** | **`0.58% – 2.34%`** |

</details>

---

## 6. Real-Hardware Performance Benchmarks

All numbers below are end-to-end or measured loop timings from real hardware runs:

| Hardware | Model & Physics | Backend & Mode | Measured Performance | Memory / Accuracy Notes |
|---|---|---|---|---|
| **NVIDIA RTX 4080 16 GB**<br/>(180 W cap, CUDA 12.1) | `625,000` Hex8 Linear Elastic (23,305 steps) | CUDA `FP32 Atomic` | **`0.530 ns/zc`** (`8.10 s` wall, `1.89 Gzones/s`) | `135.0 MB` VRAM · **`252×`** step rate vs 6-core R12 |
| **NVIDIA RTX 4080 16 GB** | `625,000` Hex8 J2 Plasticity (23,317 steps) | CUDA `FP32 Atomic` | **`0.638 ns/zc`** (`9.59 s` wall) | `152.5 MB` VRAM |
| **NVIDIA RTX 4080 16 GB** | **1.20M-element Production Pier `MirrorFull`**<br/>(`589 MB` `.k` + `dynain`, 2,000 steps) | CUDA `FP32 Atomic` | **`8.431 ns/elem-cycle`** (`20.16 s` loop + `13.05 s` parse) | **`835.8 MB`** VRAM (1.178M K&C + 17.8k beams + 53.4k CBIS) |
| **NVIDIA RTX 4080 16 GB** | `20,200`-cell 10× graded bar (M22 subcycling) | CUDA `Gather FP64/FP32` | **`92.48%`** eval savings at 16× (`86.39%` at 8×) | **`0`** relative field error vs CPU Gather across 14 configs |
| **Apple Silicon M5**<br/>(Native Metal GPU v2) | `100,000` Hex8 × 500 steps (wall incl. setup) | Metal v2 `FP32 Atomic` | Elastic **`6.21 ns/zc`** (**`5.77×`** vs 10-core CPU)<br/>J2 **`6.68 ns/zc`** (**`5.54×`** vs 10-core CPU) | Zero-copy unified RAM; supports CSCM, Tet4, Wedge6, ConWep, NRBC |
| **Multi-Core CPU (M5 / Linux i3-8100)** | `20,200`-cell 10× graded bar (8× subcycling)<br/>`40,000` K&C cells (1 → 8 threads) | CPU `Gather FP64` | **`6.72×`** (M5) / **`8.89×`** (i3-8100) wall speedup<br/>**`4.42×`** 8-thread scaling (`52.65 ns/zc`) | **`0.0`** bit-exact across threads and restart |

---

## 7. Build from Source & Quick Start

### 1. Build Solver (CMake ≥ 3.24 + C++17)

```sh
# Universal build (auto-enables Metal v2 on macOS and CUDA when nvcc is available)
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --parallel 4
ctest --test-dir build -C Release --output-on-failure

# CPU-only build
cmake -S . -B build_cpu -DCMAKE_BUILD_TYPE=Release -DOPENEXPLICIT_ENABLE_CUDA=OFF -DOPENEXPLICIT_ENABLE_METAL=OFF

# Portable CLI + optional dynamic CUDA plugin
cmake -S . -B build_portable -DCMAKE_BUILD_TYPE=Release -DOPENEXPLICIT_DYNAMIC_CUDA_PLUGIN=ON
```

> On Windows, run `check.cmd` from the repo root (auto-detects Visual Studio Build Tools and CUDA, falling back to CPU-only if CUDA is absent). Set `OPENEXPLICIT_REQUIRE_METAL=1` on Apple Silicon or `OPENEXPLICIT_REQUIRE_CUDA=1` on NVIDIA hosts to enforce live-GPU CTest runs. For building Desktop from source, see [desktop/README.md](desktop/README.md#build-from-source).

### 2. Example CLI Workflows

```sh
# 1) Hardware inventory, fail-closed deck preflight (exit 2 on blockers) & CFL mesh diagnostics
./build/openexplicit --detect-hardware --json
./build/openexplicit --check-deck examples/m22_abaqus_multistep_contact.inp --json
./build/openexplicit --mesh-quality examples/m18_gmsh_beam_v4.msh --json --export-initial-vtu initial.vtu

# 2) Apple Silicon Metal GPU v2 running CSCM concrete under ConWep blast
./build/openexplicit --backend metal --deck examples/m21_cscm_conwep.k \
  --d3plot out/d3plot --binout out/binout0000 --vtu out/panel.vtu

# 3) Two-step Abaqus preload -> explicit pulse with hyperelastic rubber & frictional contact
./build/openexplicit --deck examples/m22_abaqus_multistep_contact.inp --json bearing.json

# 4) Seismic Response Spectrum (SRSS + CQC Der Kiureghian) & Steady-State Harmonic FRF
./build/openexplicit --deck examples/m22_seismic_frame_rsa.k \
  --response-spectrum examples/m22_design_spectrum.csv --spectrum-dir X --spectrum-out rsa.json --vtu roof.vtu
./build/openexplicit --deck examples/m22_seismic_frame_rsa.k --frf 0:10:101 --frf-method modal --frf-out frf.csv

# 5) Crisfield Riks arc-length continuation & CUDA multi-rate explicit subcycling
./build/openexplicit --deck examples/m19_mises_truss_riks.inp --pvd path.pvd --json truss.json
./build/openexplicit --backend cuda --assembly gather --deck examples/m19_graded_subcycle.k --subcycle 8 --json graded.json

# 6) Dynamic restart package (continue_in_lsdyna.k verified runnable in LS-DYNA R12)
./build/openexplicit --deck examples/m9_impact.k --steps 150 \
  --d3plot out/d3plot --binout out/binout0000 --save-restart-deck out/stage
```

### 3. Python SDK (`pyopenexplicit`) Quick Example

```python
import pyopenexplicit as oe

job = oe.run_deck("examples/m9_impact.k", "impact_run", backend="cpu", d3plot=True, binout=True)
plot = oe.D3Plot(job.out_dir / "d3plot")
state = plot.read_state(-1)
ke = oe.Binout(job.out_dir / "binout0000").read("glstat", "kinetic_energy")
print("Final node 0 coords:", state.coords[0], "Final KE (J):", ke[-1])
```

<details>
<summary><b>Expand Complete CLI Reference (v3.0.0)</b></summary>

| Option | Default | Effect |
|---|---|---|
| `--detect-hardware [--json]` | — | Inspect CPU, RAM, NVIDIA driver, CUDA plugin, and Apple Metal devices |
| `--check-deck FILE [--json [PATH]]` | — | Preflight includes, parameters, keywords & formulations; exit `2` on unsupported physics |
| `--peek-lines FILE:LINE[:RADIUS]` | radius 3 | Return 1-based source line context as JSON |
| `--mesh-quality FILE` | — | Pre-solve CFL & quality scan (`--json [PATH]`, `--export-initial-vtu OUT.vtu`) |
| `--deck FILE` | — | Solve LS-DYNA (`.k`/`.key`/`.dyn`), Abaqus (`.inp`), or configured Gmsh (`.msh`) deck |
| `--gmsh-config [FILE.json]` | — | Bind material/BC JSON for Gmsh mesh (defaults to adjacent `<stem>.oe.json`) |
| `--backend cpu\|gpu\|cuda\|metal\|auto` | `cpu` | `gpu` prefers CUDA then Metal; `auto` allows multi-thread CPU fallback |
| `--prec fp64\|fp32` / `--assembly gather\|atomic` | `fp64` / `gather` | Metal requires `fp32`; `gather` is deterministic, `atomic` maximizes throughput |
| `--threads auto\|N` | `1` | CPU worker threads (`auto` uses hardware concurrency) |
| `--subcycle 2\|4\|8\|16` | off | Enable CPU / CUDA Gather multi-rate explicit CFL subcycling |
| `--implicit-solver auto\|ldl\|pcg` | `auto` | Choose sparse direct $LDL^T$ or CPU/CUDA two-level PCG equilibrium solver |
| `--eigout PATH` / `--d3eigv PATH` / `--post-modal N` | `eigout` / `d3eigv` | Modal/buckling tables, binary mode volumes, and post-event frequency comparison |
| `--rayleigh-alpha A` / `--rayleigh-beta B` | `0` | Global Rayleigh damping coefficients (with exact explicit CFL stability adjustment) |
| `--response-spectrum CSV` / `--spectrum-dir X\|Y\|Z` | — | Response spectrum analysis (`--cqc-damping`, `--spectrum-out rsa.json`, `--vtu`) |
| `--frf FMIN:FMAX:NPTS` / `--frf-method modal\|direct` | `modal` | Steady-state harmonic FRF (`--frf-damping`, `--frf-out frf.csv`) |
| `--d3plot PATH` / `--d3plot-prec sp\|dp` / `--d3plot-max-mb N` | `sp` / `1024` | Native LS-DYNA multi-volume binary output at true `1×` coordinates |
| `--binout PATH` / `--lsdyna-ascii-dir DIR` / `--db-dir DIR` | — | LSDA `binout`, native ASCII + `d3hsp`, and CSV history tables (`--db-dt S`) |
| `--vtu FILE.vtu` / `--pvd FILE.pvd` / `--vtk FILE.vtk` | — | Binary VTU/PVD time series or legacy VTK mesh (strict **`1×` true physical scale**) |
| `--save-ckpt FILE` / `--load-ckpt FILE` | — | Save or resume bit-exact binary checkpoints |
| `--save-dynain FILE` / `--save-restart-deck DIR` | — | Export deformed/history `dynain` or standalone LS-DYNA continuation stage |
| `--ipc-jsonl PATH` / `--control-file PATH` | — | Streaming JSONL events and live controls (`pause`/`resume`/`sw1`/`sw2`/`sw3`/`stop`) |

</details>

---

## 8. Repository Layout, Milestones & License

<details>
<summary><b>Expand Directory Layout & Complete M0–M23 Milestone Index</b></summary>

```text
OpenExplicit/
├── apps/fhy_gpufem_bench.cpp        # openexplicit CLI driver
├── src/
│   ├── common/                      # Shared CPU/CUDA mechanics (elements, materials, EOS, CBIS, contact, subcycling, quality)
│   ├── io/                          # LS-DYNA / Abaqus / Gmsh readers; d3plot / binout / VTU / dynain / controls
│   ├── implicit/                    # Sparse LDLᵀ/PCG, Newton/BFGS, Newmark/HHT, Riks, Lanczos, RSA & FRF
│   ├── multiphysics/                # Solid heat conduction/thermal stress/plastic heat & Biot u–p consolidation
│   ├── cpu/                         # Zero-dependency C++17 thread pool & multi-threaded explicit solver
│   └── gpu/                         # CUDA explicit/implicit/subcycling/dynamic plugin; Apple Metal GPU v2 shaders
├── desktop/                         # OpenExplicit Desktop v3.0 (Tauri v2 + React + WebGL2 + Template Studio)
├── python/                          # Zero-dependency pyopenexplicit Python 3.9+ SDK
├── examples/                        # Runnable M6–M22 engineering decks (.k / .inp / .msh / .csv)
├── tests/                           # 26 CTest suites & verified LS-DYNA R12 reference datasets
└── tools/                           # 12-case matrix generator & 3-OS release packaging utilities
```

- **M0–M4 (`v0.1`–`v0.4`)**: Updated-Lagrangian Hex8, `X0+u` FP32 shift invariance, J2/K&C concrete, Hughes–Liu rebar beams, `CBIS`, rigid-plate friction, 1.2M-element bridge-pier GPU validation, multi-thread CPU.
- **M5–M10 (`v0.5`–`v1.0.0`)**: Recursive preprocessor & fail-closed preflight, mixed solids, CSCM/ConWep/NRBC, shells/beams/cables/discrete, 3D general contact, VTU/CSV/two-way `dynain`, 12-case SCNet R12 blind validation.
- **M11–M16 (`v1.1`–`v2.0.0`)**: Native `d3plot`/`binout`/R12 dynamic restart, implicit statics/dynamics/modal/buckling & phase transfer, decoupled EOS/JC/geotech/hyperelastic/foam/16-ply composites, thermal & Biot multiphysics, dynamic CUDA plugin & Tauri v2 Desktop.
- **M17–M20 (`v2.1`–`v2.5.0`)**: Apple Silicon native Metal GPU, Abaqus/Gmsh readers & CFL quality highlighting, Crisfield Riks arc-length, multi-rate subcycling, device-resident CUDA multiphysics, `d3plot`/`d3eigv` player, Curve Compare, DOE sweep & `pyopenexplicit` SDK.
- **M21–M23 (`v2.6`–`v3.0.0`)**: Verified double-precision R12 M13–M15 regressions, Apple Metal GPU v2 (CSCM/Tet4/Wedge6/ConWep/NRBC), two-step Abaqus/hyperelastic/contact/thermal, seismic SRSS/CQC + Rayleigh + FRF, RTX 4080 CUDA subcycling, Desktop v3.0 native WebGL2 viewport (XYZ solid caps + 2×/4× transparent PNGs) & 6-template parametric studio.

</details>

- **Citation**: See [CITATION.cff](CITATION.cff).
- **License**: Released under the **[MIT License](LICENSE)** — free to compile, modify, and integrate in academic or commercial projects. Contributions are welcome via [CONTRIBUTING.md](CONTRIBUTING.md).
