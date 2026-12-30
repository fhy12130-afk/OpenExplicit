<div align="center">

# OpenExplicit

**Vendor-independent, zero-dependency open-source explicit finite element kernel**<br/>
**Run verified nonlinear structural simulations on whatever compute you have — whether a consumer GPU or any standard CPU**

[简体中文](README.md) · [Roadmap](ROADMAP.md) · [M3b/M3c solver and validation](STRUCTURAL.md) · [Changelog](CHANGELOG.md) · [Contributing](CONTRIBUTING.md)

[![License: MIT](https://img.shields.io/badge/License-MIT-crimson.svg)](LICENSE)
![C++17](https://img.shields.io/badge/Standard-C%2B%2B17%20%7C%20CUDA%2017-2563eb)
![Zero Dependencies](https://img.shields.io/badge/Dependencies-Zero-059669)
![Backends](https://img.shields.io/badge/Backends-CPU%20%7C%20CUDA%20GPU-7c3aed)
[![CI](https://github.com/fhy12130-afk/OpenExplicit/actions/workflows/ci.yml/badge.svg)](https://github.com/fhy12130-afk/OpenExplicit/actions/workflows/ci.yml)

</div>

---

## Why OpenExplicit?

High-fidelity explicit structural simulations — impact, post-disaster residual capacity, and large-deformation elastoplastic pushdown — have long been gated behind two barriers:

1. **Software & License Lock-in**: Workflows are tightly bound to proprietary commercial solvers and expensive per-core licenses. Without a specific OS setup, license server, or HPC queue allocation, existing hardware — gaming GPUs, desktops, and laptops — sits idle.
2. **Hardware Under-utilization**: Legacy CPU-centric MPI loops often take hours on million-DOF, 100k-step explicit analyses, while partial user-subroutine plugins remain bottlenecked by host-loop communication and non-material stages (capped near `~1.5×` by Amdahl's law).

**OpenExplicit** is built around a simple principle: **decouple explicit finite element computation from proprietary software and specific hardware.**

- **Compute Anywhere**: Zero mandatory external dependencies (pure `C++17`, with optional `CUDA 17` — no MPI, Boost, Eigen, or proprietary runtime required). Compile and run out-of-the-box on any laptop CPU (`x86_64` or Apple Silicon `ARM64`), or switch seamlessly to a full device-resident CUDA backend on any NVIDIA GPU for two-orders-of-magnitude per-step throughput gains.
- **Single Mathematical Source of Truth**: CPU and CUDA backends share the exact same element kinematics, objective stress rates, constitutive laws, and double-precision step clock ([`src/common/`](src/common/)). In deterministic `Gather` mode, CPU and GPU match to machine precision (`~10⁻¹⁵`).
- **Physics First, Verified Four Ways**: Zero tuned fudge factors. Every element formulation, hourglass control, plasticity law, and checkpoint restart is verified against **analytical solutions, CPU↔GPU cross-backend parity, and independent commercial reference runs (LS-DYNA R12)**.

---

## Architecture & Features (v0.2.0)

```mermaid
flowchart LR
    CLI["CLI (openexplicit)<br/>& C++ Header/Lib API"] --> Core["Shared Physics & Time-Marching Core (src/common/)<br/>• Exact-volume 1-pt Hex8 + FB stiffness hourglass<br/>• Jaumann rate + mixed-hardening J2 plasticity<br/>• X0 + u split against FP32 large-coordinate ULP loss<br/>• FP64 clock & lossless binary checkpointing"]
    Core --> CPU["Pure C++17 CPU Backend (src/cpu/)<br/>Linux · macOS · Windows<br/>x86_64 & ARM64 zero-dependency"]
    Core --> GPU["Resident CUDA Backend (src/gpu/)<br/>SoA device layout · zero per-step host copy<br/>Gather (deterministic) / Atomic (peak speed)"]
```

- **Dual Backends & Dual Precision (`CPU | CUDA` × `FP32 | FP64`)**: CMake automatically probes for `nvcc`. Systems without CUDA build the pure CPU backend cleanly; systems with CUDA compile the full device-resident solver targeting native GPU architectures (`CMAKE_CUDA_ARCHITECTURES=native`).
- **Deterministic `Gather` & High-Throughput `Atomic` Assembly**: Choose CSR `Node-to-Corner` deterministic nodal force gathering for bitwise regression checks, or direct device `Atomic` scattering for maximum memory-bandwidth efficiency.
- **Large-Coordinate `FP32` Shift Invariance (`X0 + u` Split)**: At structural coordinates around $y = 3.0\text{ m}$, `1 ULP` in `FP32` is `0.238 μm`, swallowing sub-micron quasi-static step increments (`~0.117 μm/step`) if deformed coordinates are stored directly. OpenExplicit stores reference coordinates `X0` and displacements `u` separately, forming local element edges via `(X0_j - X0_0) + (u_j - u_0)` while keeping the step clock, prescribed motion, and energy reductions in `FP64`. Translating a model by `--y-offset 3.0` produces bit-identical `FP32` histories across tens of thousands of steps.
- **Mixed-Hardening J2 Elastoplasticity**: Rate-independent isotropic + kinematic hardening (`0 <= beta <= 1`, equivalent to `*MAT_PLASTIC_KINEMATIC`) with radial return on relative deviatoric stress, Jaumann rate updates for both Cauchy stress $\boldsymbol{\sigma}$ and 6-component deviatoric backstress $\boldsymbol{\alpha}$, and exact finite-rotation integration under pure spin. Elastic runs incur zero plastic memory allocation or bandwidth overhead.
- **Bit-Exact Binary Checkpoint / Restart**: Compact little-endian SoA snapshots protected by topology hashes, physical setup fingerprints, and a 64-bit `FNV-1a` checksum footer. Cold restarts match continuous runs **bit-for-bit (`0.0` difference)** in `CPU` and `CUDA Gather` modes, and support lossless `Gather ↔ Atomic` conversion across restarts.

---

## Verification & Benchmarks

### 1. Four-Way Accuracy Verification

Benchmark specimen: `0.20 m × 1.00 m × 0.20 m` axial compression bar (`Mesh-S`: `10×50×10 = 5,000` Hex8 elements, $E = 30\text{ GPa},\, \nu = 0.20,\, \rho = 2400\text{ kg/m}^3$, smooth quintic displacement ramp $T = 20\text{ ms}$).

| Case | Reference / Backend | End Reaction (kN) | Axial Stress $\sigma_{yy}$ (MPa) | Lateral Expansion (mm) | Mean $\bar{\varepsilon}^p$ | Internal Energy $IE$ (J) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **M1 Linear Elastic**<br/>($\delta = 1.0\text{ mm}$) | Small-strain analytical | `1200.000` | `-30.0000` | `0.040000` | `0` | `600.000` |
| | LS-DYNA R12 (`MAT_001`) | `1201.081` | `-30.0188` | `0.040025` | `0` | `600.376` |
| | **OpenExplicit CPU FP64** | **`1201.082`** | **`-30.0188`** | **`0.040025`** | **`0`** | **`600.376`** |
| | **OpenExplicit CUDA FP32 Gather** | **`1201.082`** | **`-30.0188`** | **`0.040025`** | **`0`** | **`600.376`** |
| **M2 Mixed J2 Plastic**<br/>($\delta = 2.0\text{ mm}$,<br/>$\sigma_{y0}=20\text{ MPa}$,<br/>$E_t=3\text{ GPa},\,\beta=0.5$) | Small-strain analytical | `960.000` | `-24.0000` | `0.152000` | `1.200000e-3` | `1440.000` |
| | LS-DYNA R12 (`MAT_003`) | `961.602` | `-24.0035` | `0.152215` | `1.201886e-3` | `1441.340` |
| | **OpenExplicit CPU FP64** | **`961.644`** | **`-24.0036`** | **`0.152217`** | **`1.201882e-3`** | **`1441.347`** |
| | **OpenExplicit CUDA FP32 Gather** | **`961.645`** | **`-24.0036`** | **`0.152217`** | **`1.201882e-3`** | **`1441.347`** |

- **CPU ↔ GPU Parity**: Relative difference of **`2.9 × 10⁻¹⁵`** in `Gather` mode after `4,660+` explicit cycles.
- **Agreement with LS-DYNA R12**: `0.00006%` force difference in linear elasticity; `0.0042%` force difference, `0.00046%` stress difference, and `2 nm` plastic incompressible lateral expansion difference in mixed-hardening J2 plasticity.
- **Bit-Exact Restart**: Splitting `0→10 ms` (save & exit) + `10→20 ms` (cold reload) on both `5,000` and `625,000` elements (`148.17 MB` snapshot) yields **`0.0` bitwise error** across all fields in `CPU` and `CUDA Gather` modes.

### 2. 625,000-Element GPU Throughput (Power-Capped 180 W RTX 4080)

Mesh: `Mesh-L` (`50×250×50 = 625,000` Hex8 elements, `645,201` nodes, `~1.94M` DOFs), full `20 ms` trajectory (`>23,300` cycles = **`1.457 × 10¹⁰` zone-cycles**).<br/>
Hardware: NVIDIA GeForce RTX 4080 16 GB (**capped at 180 W**), Windows 11, MSVC 19.38 + CUDA 12.1.

| Material | Backend & Precision | Assembly | Steps | Loop Time (s) | End-to-End Wall (s) | `ns / zone-cycle` | Throughput (`Gzones/s`) | Solver VRAM |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Linear Elastic | **CUDA FP32** | `Atomic` | `23,305` | `7.727` | **`8.100`** | **`0.530`** | **`1.89`** | **`135.0 MB`** |
| Linear Elastic | **CUDA FP32** | `Gather` | `23,305` | `13.346` | **`13.606`** | **`0.916`** | **`1.09`** | `187.1 MB` |
| Mixed J2 Plastic | **CUDA FP32** | `Atomic` | `23,317` | `9.302` | **`9.592`** | **`0.638`** | **`1.57`** | **`152.5 MB`** |
| Mixed J2 Plastic | **CUDA FP32** | `Gather` | `23,317` | `14.787` | **`15.148`** | **`1.015`** | **`0.99`** | `204.7 MB` |
| Linear Elastic | CUDA FP64 *(2,000 steps)* | `Gather` | `2,000` | `7.728` | `8.041` | `6.182` | `0.16` | `320.8 MB` |

---

## Quick Start

### Prerequisites
- **Required**: `CMake >= 3.24` and any `C++17` compiler (GCC 9+, Clang 11+, AppleClang, or MSVC 2019+)
- **Optional**: `CUDA Toolkit >= 11.8` (automatically detected; falls back cleanly to CPU-only when absent)

### Build & Run Tests (CPU-Only — Linux / macOS / Windows)

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DOPENEXPLICIT_ENABLE_CUDA=OFF
cmake --build build -j4
ctest --test-dir build --output-on-failure -V
```

### Build & Run Tests with CUDA GPU Acceleration

```bash
# Auto-detects the installed NVIDIA GPU architecture (native)
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j4
ctest --test-dir build --output-on-failure -V
```

On Windows, you can also run `check.cmd` directly from the repository root — it locates Visual Studio Build Tools and CUDA automatically (or falls back to a CPU-only build and test run if CUDA is not installed).

### Example CLI Commands

```bash
# Pure CPU run (5,000 Hex8, FP64) with CSV time-history and JSON summary
./build/openexplicit --mesh s --backend cpu --prec fp64 --csv history.csv --json summary.json

# Full 625,000-element J2 mixed-hardening elastoplastic compression on GPU (FP32 Atomic)
./build/openexplicit --mesh l --backend gpu --prec fp32 --assembly atomic \
  --material j2 --sigy 2e7 --etan 3e9 --beta 0.5 --delta 0.002 --tend 0.020

# Lossless binary checkpoint at 10 ms and cold-start resume to 20 ms
./build/openexplicit --mesh s --material j2 --delta 0.002 --tend 0.010 --save-ckpt half.bin
./build/openexplicit --mesh s --material j2 --delta 0.002 --load-ckpt half.bin --tend 0.020
```

---

## Roadmap

See [ROADMAP.md](ROADMAP.md) for details:
- [x] **M1**: Updated-Lagrangian Hex8, exact-volume FB stiffness hourglass, `X0 + u` FP32 shift invariance, `CPU / CUDA` × `Gather / Atomic` parity.
- [x] **M2**: Mixed-hardening J2 elastoplasticity, objective Jaumann integration, bit-exact binary checkpoint/restart, quasi-static rate-sensitivity benchmarks.
- [ ] **M3**: Three-surface concrete damage/softening + tabulated compaction EOS + erosion, 4-IP Hughes-Liu bending rebar beams, immersed beam-in-solid momentum coupling, and rigid-plate frictional contact.
- [ ] **M4**: Open unstructured mesh I/O (`.k` / `.inp` / VTK / HDF5 at true `1×` deformation scale) and multi-threaded CPU execution so multi-core CPU machines without discrete GPUs also run at full parallel throughput.

---

## License

Released under the **[MIT License](LICENSE)**. Contributions are welcome — please see [CONTRIBUTING.md](CONTRIBUTING.md).
