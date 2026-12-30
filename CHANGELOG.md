# Changelog

All notable changes to **OpenExplicit** are documented in this file.

## [0.2.0] - 2026-12-30

### Added
- **OpenExplicit Open-Source Release**: Portable cross-platform CMake build (`openexplicit` CLI + `namespace openexplicit` C++ API) supporting Linux, macOS (`x86_64` & Apple Silicon `ARM64`), and Windows (`MSVC`) with automatic CUDA detection (`CMAKE_CUDA_ARCHITECTURES=native`) and zero-dependency pure CPU fallback.
- **Mixed-Hardening J2 Elastoplasticity (`--material j2`)**: Rate-independent isotropic + kinematic hardening (`0 <= beta <= 1`, benchmarked against LS-DYNA R12 `*MAT_PLASTIC_KINEMATIC` within `0.0042%` reaction force and `0.00046%` axial stress), objective Jaumann rate updates for stress and 6-component deviatoric backstress, exact finite-rotation spin integration, and monotonic/cyclic quintic displacement profiles.
- **Bit-Exact Binary Checkpoint / Restart (`--save-ckpt` / `--load-ckpt`)**: Compact little-endian SoA snapshots with topology/setup hashes, 64-bit `FNV-1a` integrity footer, bitwise-identical (`0.0` error) cold restart in `CPU` and `CUDA Gather` modes, and cross-mode `Gather ↔ Atomic` restart conversion.
- **Verification & Tooling**: `test_m2_j2_restart` CTest suite (constitutive unit tests, cyclic Bauschinger response, corruption rejection, and CPU/CUDA restart parity) and `tools/gen_m2_lsdyna_deck.py`.

## [0.1.0] - 2026-12-30

### Added
- **Explicit Updated-Lagrangian Hex8 Core**: Exact-volume 1-point trilinear hexahedral element, 4-mode Flanagan-Belytschko stiffness hourglass control, linear/quadratic bulk viscosity, and variable-step central-difference time integration.
- **Large-Coordinate `FP32` Shift Invariance**: Reference/displacement `X0 + u` split with `FP64` step clock, boundary evaluation, and energy reductions, eliminating `FP32` ULP stagnation at meter-scale coordinates.
- **CPU & Full-Resident CUDA Backends**: Shared physics headers with deterministic CSR `Gather` and high-throughput `Atomic` nodal assembly (`0.530 ns/zone-cycle` / `8.10 s` end-to-end on 625,000 Hex8 elements over 23,305 steps on a 180 W RTX 4080).
- **Verification & Tooling**: `test_hex8_unit`, `test_m1_bar_5k`, and `tools/gen_m1_lsdyna_deck.py`.
