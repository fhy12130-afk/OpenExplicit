<div align="center">

# OpenExplicit

**Vendor-independent, zero-dependency open-source explicit finite element kernel**<br/>
**Run verified nonlinear structural simulations on whatever compute you have — whether a consumer GPU or any multi-core CPU**

[简体中文](README.md) · [Roadmap](ROADMAP.md) · [Structural Solver & Deck Spec](STRUCTURAL.md) · [Changelog](CHANGELOG.md) · [Contributing](CONTRIBUTING.md)

[![License: MIT](https://img.shields.io/badge/License-MIT-crimson.svg)](LICENSE)
![Version](https://img.shields.io/badge/Release-v0.9.0-0ea5e9)
![C++17](https://img.shields.io/badge/Standard-C%2B%2B17%20%7C%20CUDA%2017-2563eb)
![Zero Dependencies](https://img.shields.io/badge/Dependencies-Zero-059669)
![Backends](https://img.shields.io/badge/Backends-Multi--Thread%20CPU%20%7C%20CUDA%20GPU-7c3aed)
[![CI](https://github.com/fhy12130-afk/OpenExplicit/actions/workflows/ci.yml/badge.svg)](https://github.com/fhy12130-afk/OpenExplicit/actions/workflows/ci.yml)

</div>

---

## Why OpenExplicit?

High-fidelity explicit structural simulations — impact, post-blast residual capacity, and large-deformation reinforced-concrete pushdown — have long been gated behind two barriers:

1. **Software & License Lock-in**: Workflows are tightly bound to proprietary commercial solvers and expensive per-core licenses. Without a specific OS setup, license server, or HPC queue allocation, existing hardware — gaming GPUs, desktops, and laptops — sits idle.
2. **Hardware Under-utilization**: Legacy CPU-centric MPI loops often take `5–9 hours` on million-element, 100k-step explicit pushdown analyses, while partial user-material subroutines remain bottlenecked by beam-in-solid coupling (`~35%`) and host-loop communication (capped near `~1.5×` by Amdahl's law).

**OpenExplicit** is built around a simple principle: **decouple explicit finite element computation from proprietary software and specific hardware.**

- **Compute Anywhere**: Zero mandatory external dependencies (pure `C++17`, with optional `CUDA 17` — no MPI, Boost, Eigen, or proprietary runtime required). Laptop and desktop CPUs (`x86_64` or Apple Silicon `ARM64`) saturate all cores via a built-in `C++17` thread pool; machines with an NVIDIA GPU switch seamlessly to a full device-resident CUDA backend.
- **Single Mathematical Source of Truth**: Multi-threaded CPU and CUDA backends share the exact same element kinematics, objective stress rates, constitutive laws, contact/coupling kernels, and `FP64` step clock ([`src/common/`](src/common/)). In deterministic `Gather` mode, `1..N` CPU threads and CUDA match to machine precision with **`0.0` bit-exact** cross-thread checkpoint/restart.
- **Open Deck I/O & Physics-First Verification**: Includes a single-pass streaming LS-DYNA `.k` + `dynain` unstructured deck reader (loading a `589 MB`, `1.20M`-element blast-damaged bridge pier in `13.0 s`) and a strict **`1×` true physical deformation scale** `.vtk` and `.vtu` exporter with `.pvd` time series. See [M5 regression cases](STRUCTURAL.md#m5-regression-cases) for the assumptions and limits of the numerical comparisons.

---

## Architecture & Features (v0.9.0)

M9 exports the [mixed impact example](examples/m9_impact.k) as nine frames, eight history tables, a final grid and a `dynain` file for the next loading stage.

```sh
./build/openexplicit --deck examples/m9_impact.k --pvd impact.pvd --vtu final.vtu --db-dir history --save-dynain stage1.dynain
```

Open `impact.pvd` in ParaView and press Play. Points already contain **1×** physical coordinates `X0 + u`. Applying Warp By Vector again doubles the displacement. Deck intervals apply by default. Override them with `--plot-dt` or `--plot-every` and `--db-dt`. Include `stage1.dynain` alongside the topology, materials, sections and new loading conditions for the next stage. See [sampling, table fields and springback](STRUCTURAL.md#m9-output-and-springback).

M8 adds 3D spatial hashing for multiple contact interfaces, rigid impacts, self-contact, eroding surfaces and tied meshes. Try the [oblique hammer](examples/m8_oblique_drop.k) and see [contact output, limitations and R12 comparisons](STRUCTURAL.md#m8-general-3d-contact).

M7 adds quadrilateral and triangular shells, general beam sections, trusses, prestressed cables, discrete springs, dampers and point masses. Try the [mixed model](examples/m7_mixed.k) or the [oscillator](examples/m7_sdof.k). The [verification notes](STRUCTURAL.md#m7-verification) cover load-curve sensitivity and the open 25 ms R12 displacement discrepancy.

M6 adds rate-sensitive steel and concrete, MAT_159 CSCM, ConWep pulses, pressure loads, initial velocities, multi-criterion erosion and absorbing boundaries. Start with the [reinforced concrete panel](examples/m6_rc_panel.k) and review the [unit conventions and R12 comparisons](STRUCTURAL.md#m6-dynamic-materials-and-loads).

```mermaid
flowchart LR
    IO["Open I/O & Generators (src/io/)<br/>• Single-pass .k + dynain reader<br/>• Parametric RC columns & bars<br/>• True 1x-scale VTK Grid exporter"] --> Core["Shared Physics & Coupled Core (src/common/)<br/>• Exact-volume Hex8 + FB hourglass + X0+u split<br/>• Elastic / Mixed J2 / K&C 3-surface concrete + EOS<br/>• 6-DOF 4-IP Hughes-Liu rebar + CBIS coupling<br/>• RZ rigid-plate frictional contact + binary restart"]
    Core --> CPU["Multi-Threaded C++17 CPU (src/cpu/)<br/>Persistent ThreadPool (--threads auto)<br/>0.0 bit-exact Gather across 1..N threads"]
    Core --> GPU["Resident CUDA Backend (src/gpu/)<br/>Zero per-step host copy · 1.2M elems in 836 MB VRAM<br/>Gather (deterministic) / Atomic (peak throughput)"]
```

- **Multi-Threaded C++17 CPU & Resident CUDA GPU (`--backend cpu|gpu`, `--threads N|auto`)**: Persistent `C++17` worker pool with zero overhead at `threads=1`, `0.0` bit-exact `Gather` across `1..N` threads, and lock-free atomic CAS for `Atomic` mode (verified clean under ASan/UBSan/TSan). On CUDA, every integration phase stays 100% resident in VRAM with embedded PTX for forward GPU architecture compatibility.
- **Large-Coordinate `FP32` Shift Invariance (`X0 + u` Split)**: Separates reference coordinates `X0` from displacements `u` while keeping the step clock and prescribed motion in `FP64`, preventing sub-micron quasi-static increments from being swallowed by `FP32` ULP rounding at meter-scale coordinates (`y = 3.0 m`).
- **K&C Release III Concrete (`--material kc`), Compaction EOS, Erosion & `dynain` Bridge**: Three-surface (`yield / maximum / residual`) pressure-dependent concrete damage (`40.43 MPa` baseline + auto-scaling for arbitrary `A0 < 0`), Willam-Warnke Lode-angle section, non-associative dilation, crack-band fracture-energy regularization (`wc`), 10-point tabulated compaction EOS, volumetric/principal-strain erosion (`*MAT_ADD_EROSION`), and 15-slot `*INITIAL_STRESS_SOLID` (`NHISV=8, IVEFLG=1`) ASCII import/export.
- **6-DOF Hughes-Liu Rebar Cage, `CBIS` Coupling & `RZ` Rigid-Plate Frictional Contact**: Corotational 4-fiber circular Hughes-Liu beams (`*INITIAL_STRESS_BEAM` 60-field import and export), immersed Beam-in-Solid (`CBIS`) momentum projection with automatic permanent unbinding upon concrete erosion, 2D-bucketed two-way `SOFT=1` Coulomb frictional contact with `RZ` eccentric plate tilt, global mass damping, physical gravity, selective mass scaling (`DT2MS`), and cross-section force planes.
- **Streaming `.k` / `dynain` Reader & True `1×`-Scale VTK Writer**: Parses free comma format and touching fixed-width columns (`10I8`, `I8+3F16`, `8F10`, `5F16`) in a single pass, and writes deformed `VTK_HEXAHEDRON` + `VTK_LINE` meshes at exact physical coordinates `X0 + 1.0 * u` (never magnifying displacements).

---

## Verification & Benchmarks

### 1. Multi-Level Verification Against Analytical Solutions & LS-DYNA R12

| Verification Case | LS-DYNA R12 Reference | OpenExplicit (CPU / CUDA) | Difference |
| :--- | :---: | :---: | :---: |
| **M1 Linear Elastic Bar** (`5,000` Hex8, $\delta=1\text{ mm}$) | `1201.081 kN` (`600.376 J`) | **`1201.082 kN`** (`600.376 J`) | **`0.00006%`** |
| **M2 Mixed-Hardening J2 Bar** (`5,000` Hex8, $\delta=2\text{ mm},\,\beta=0.5$) | `961.602 kN` (`0.152215 mm`) | **`961.644 kN`** (`0.152217 mm`) | **`0.0042%`** |
| **M3a K&C Uniaxial Compression** (`10 mm` cube, $-0.6\%$) | Peak `-40.349 MPa` · $\delta=1.8559$ | **`-40.455 MPa`** · $\delta=$ **`1.8536`** | **`0.26%` / `0.12%`** |
| **M3a K&C Uniaxial Tension** (`10 mm` cube, $+0.25\%$) | Peak `+3.528 MPa` → `0.000` | **`+3.543 MPa`** → **`0.000 MPa`** | **`0.42%`** |
| **M3a K&C Hydrostatic Compaction EOS** ($e_v = -0.09494$) | `567.282 MPa` | **`567.248 MPa`** ($K_u = 30.83\text{ GPa}$) | **`0.006%`** |
| **M3a K&C 10 MPa Triaxial Compression** ($-1.0\%$) | `-94.627 MPa` | **`-94.715 MPa`** | **`0.093%`** |
| **M3b $\phi 16$ Cantilever Large Plastic Bending** ($+15\text{ mm}$) | `354.90 N·m` · `1807.1 N` | **`355.11 N·m`** · **`1839.5 N`** | **`0.06%` / `1.79%`** |
| **M3b CBIS Composite Axial Stiffness** (target `400.85 MN/m`) | — | **`400.16 – 402.02 MN/m`** | **`≤ 0.29%`** |

### 2. M3d Damaged RC Column Residual-Capacity Pushdown (Identical `.k` Deck: LS-DYNA R12 vs OpenExplicit CPU & CUDA)

Specimen: `0.16 × 0.48 × 0.16 m` K&C `40.43 MPa` concrete column + 4 $\phi 16$ longitudinal bars + 5 $\phi 8$ stirrup hoops (`CBIS`) + `RZ`-free rigid top plate (`SOFT=1, μ=0.3`), pushed down `4.0 mm` over `15 ms` (`tools/gen_m3d_rc_column_deck.py`).

| Damage Preset | Solver & Backend | Peak Capacity $P_{\text{peak}}$ (kN) | Capacity Loss | Mid-Height Rebar Force (kN) | Mid-Height Rebar Share | Plate Tilt $\theta_z$ (rad) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **`intact`** | LS-DYNA R12 | `1589.88` | `0.0%` | `341.26` | `32.4%` | `+0.00003` (`≈ 0`) |
| | **OpenExplicit CPU FP64 (4T)** | **`1652.75`** | **`0.0%`** | **`338.88`** *(0.70% diff)* | `25.3%` | **`0.00000`** |
| | **OpenExplicit CUDA FP32** | **`1652.74`** | **`0.0%`** | **`338.88`** | `25.3%` | **`0.00000`** |
| **`pre_damaged`**<br/>($+X$ zone $\lambda_0=3.5\times 10^{-4}$) | LS-DYNA R12 | `1442.44` | `-9.27%` | `341.48` | `36.5%` | `-0.00498` |
| | **OpenExplicit CPU FP64 (4T)** | **`1536.41`** | **`-7.04%`** | **`339.51`** *(0.58% diff)* | `28.8%` | **`-0.00273`** |
| | **OpenExplicit CUDA FP32** | **`1536.42`** | **`-7.04%`** | **`339.51`** | `28.8%` | **`-0.00273`** |
| **`crater`**<br/>($+X$ spalled crater,<br/>exposed $\phi 16$ bars) | LS-DYNA R12 | `769.50` | `-51.60%` | `337.51` | `62.8%` | `-0.01348` |
| | **OpenExplicit CPU FP64 (4T)** | **`856.98`** | **`-48.15%`** | **`329.63`** *(2.34% diff)* | **`49.0%`** | **`-0.01116`** |
| | **OpenExplicit CUDA FP32** | **`857.03`** | **`-48.15%`** | **`329.66`** | **`49.0%`** | **`-0.01115`** |

### 3. Hardware Throughput: Million-Element Bridge Pier on 180 W RTX 4080 & Multi-Core Laptop CPU

| Model & Physics | Elements | Backend & Mode | Steps | Loop Time | `ns / elem-cycle` | **Solver VRAM** | Notes |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: | :--- |
| **`Mesh-L` Linear Elastic** | `625,000` Hex8 | CUDA `FP32 Atomic` | `23,305` | `7.73 s` (`8.10 s` wall) | **`0.530`** (`1.89 Gz/s`) | **`135.0 MB`** | **`252×`** faster step rate vs 6-core R12 |
| **`Mesh-L` Mixed J2 Plastic** | `625,000` Hex8 | CUDA `FP32 Atomic` | `23,317` | `9.30 s` (`9.59 s` wall) | **`0.638`** (`1.57 Gz/s`) | **`152.5 MB`** | Full 20 ms trajectory `< 10 s` |
| **`Mesh-L` K&C Concrete** | `625,000` Hex8 | CUDA `FP32 Atomic` | `2k` / `12k` | `3.78 s` / `54.34 s` | **`3.03`** / **`7.25`** | **`153.1 MB`** | Exact `FP64` 3-surface + EOS return |
| **Production Blast-Damaged Pier (`MirrorFull`, `589 MB` `.k`+`dynain`)** | **`1,195,448`**<br/>(`1.178M` K&C + `17.8k` beams) | **CUDA `FP32 Atomic`** | `2,000`<br/>*(137,220 full)* | `20.16 s`<br/>*(parse `13.05 s`)* | **`8.431`** | **`835.8 MB`**<br/>*(< 11% of 8 GB GPU)* | **`~23.1 min`** projected full pushdown vs **`6.17 h`** on 6-core R12 (**`~16×`**) |
| **40k K&C Concrete on Laptop CPU** | `40,000` Hex8 | Apple M5 CPU `FP64 Gather` (`1→8` threads) | `500` | `4.65 s → 1.05 s` | `232.6 →` **`52.65`** | `0` (Host RAM) | **`4.42×`** CPU scaling, **`0.0` bit-exact** |

---

## Quick Start

### Build & Run Verification Suite (CPU-Only — Linux / macOS / Windows)

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DOPENEXPLICIT_ENABLE_CUDA=OFF
cmake --build build -j4
ctest --test-dir build --output-on-failure -V
```

### Build & Run with CUDA GPU Acceleration

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j4
ctest --test-dir build --output-on-failure -V
```

On Windows, simply run `check.cmd` from the repository root (auto-detects Visual Studio Build Tools and CUDA, or falls back to CPU-only when CUDA is absent).

### Example CLI Workflows

```bash
# Built-in cratered RC column pushdown using all CPU cores + true 1x-scale VTK export
./build/openexplicit --rc-column crater --threads auto --vtk crater_1x.vtk --csv crater.csv --json crater.json

# Generate an LS-DYNA .k deck (intact | pre_damaged | crater) and run it on GPU or multi-core CPU
python3 tools/gen_m3d_rc_column_deck.py --preset pre_damaged --out rc_predamaged.k
./build/openexplicit --check-deck rc_predamaged.k --json compatibility.json
./build/openexplicit --deck rc_predamaged.k --backend gpu --prec fp32 --assembly atomic --vtk predamaged_1x.vtk

# Stream a million-element engineering .k + dynain deck directly onto GPU with binary checkpointing
./build/openexplicit --deck main.k --backend gpu --prec fp32 --assembly atomic --steps 50000 --save-ckpt pier_50k.bin
./build/openexplicit --deck main.k --backend gpu --prec fp32 --assembly atomic --load-ckpt pier_50k.bin --vtk pier_final.vtk
```

---

## Roadmap

See [ROADMAP.md](ROADMAP.md) for details:
- [x] **M1**: Updated-Lagrangian Hex8, exact-volume FB stiffness hourglass, `X0 + u` FP32 shift invariance, `CPU / CUDA` × `Gather / Atomic` parity.
- [x] **M2**: Mixed-hardening J2 elastoplasticity, objective Jaumann integration, bit-exact binary checkpoint/restart.
- [x] **M3**: K&C three-surface concrete damage + tabulated compaction EOS + erosion + 15-slot `dynain`, 6-DOF 4-IP Hughes-Liu rebar beams + `CBIS` coupling, `RZ` rigid-plate frictional contact, R12-verified RC column presets, and `1.20M`-element production bridge-pier GPU validation.
- [x] **M4**: Zero-dependency `C++17` multi-threaded CPU pool (`0.0` bit-exact `Gather` across thread counts), single-pass streaming `.k` / `dynain` unstructured reader, and strict `1×` true-deformation-scale `.vtk` exporter.
- [x] **M5** adds [deck checks](STRUCTURAL.md#m5-input-and-compatibility), per-part materials, mixed Hex8 / Wedge6 / Tet4, selective loads, section planes and six-DOF rigid bodies.
- [x] **M6–M8** add rate-dependent materials, blast loads, shells, beam and cable sections, discrete elements and 3D contact.
- [x] **M9** adds binary VTU/PVD output, eight CSV databases and two-way `dynain` transfer for solids, beams and shells.

---

## License

Released under the **[MIT License](LICENSE)**. Contributions are welcome — please see [CONTRIBUTING.md](CONTRIBUTING.md).
