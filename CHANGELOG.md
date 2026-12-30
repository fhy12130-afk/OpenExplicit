# Changelog

All notable changes to **OpenExplicit** are documented in this file.

## [0.4.0] - 2026-12-30

### Added
- **Zero-Dependency Multi-Threaded CPU Backend (`--threads N|auto`)**: Persistent standard `C++17` worker pool (`src/cpu/thread_pool.hpp`) accelerating both structured bar (`solve_cpu`) and coupled structural (`solve_structural_cpu`) solvers. Deterministic `Gather` assembly produces **bit-exact (`0.0` difference)** trajectories, samples, and checkpoints across `1..N` threads and cross-thread restarts; `Atomic` assembly uses lock-free CAS/fetch-add primitives (`src/common/structural_atomic.hpp`, verified clean under ASan/UBSan/TSan). Achieves `4.42×` speedup (`52.65 ns/zone-cycle` in `FP64`) on 40,000 K&C concrete elements on an Apple Silicon laptop CPU.
- **Single-Pass Streaming LS-DYNA `.k` / `dynain` Unstructured Deck Reader (`--deck PATH`, `src/io/k_reader.hpp`)**: Parses both free comma-delimited cards and touching fixed-width columns (`10I8`, `I8+3F16`, `8F10`, `5F16`), `_TITLE` and `_ID` keyword blocks, arbitrary node/element IDs, beam orientation nodes (`N3`), rigid-plate Hex8 parts (`*MAT_RIGID`), `*CONSTRAINED_BEAM_IN_SOLID`, `*CONTACT_AUTOMATIC_SURFACE_TO_SURFACE`, `*DAMPING_GLOBAL`, `*LOAD_BODY_Y`, `*DATABASE_CROSS_SECTION_PLANE`, and `*INITIAL_STRESS_{SOLID,BEAM}`. Verified on a `589 MB` real blast-damaged bridge-pier deck (`1,177,674` K&C solids + `17,774` rebar beams + `1,352` rigid solids + full `dynain` initial stresses), parsing in `13.0 s` and running on a 180 W RTX 4080 in `835.8 MB` VRAM at `8.43 ns/elem-cycle`.
- **True `1×`-Scale VTK Unstructured Grid Exporter (`--vtk PATH`, `src/io/vtk_writer.hpp`)**: Exports deformed `VTK_HEXAHEDRON` solids and `VTK_LINE` rebar beams at exact physical coordinates `X0 + 1.0 * u` (never magnifying deformation), with nodal displacement/velocity vectors and element `part_id`, `alive`, `pressure_pa`, `von_mises_pa`, and `damage_or_epsp` cell fields.
- **M3d Parametric RC Column Pushdown Suite (`--rc-column intact|pre_damaged|crater`, `src/common/rc_column.hpp`, `tools/gen_m3d_rc_column_deck.py`)**: Coupled K&C concrete + $\phi 16$/$\phi 8$ rebar cage + `CBIS` + `RZ`-free rigid loading plate residual-capacity benchmarks verified against LS-DYNA R12 (`test_m3d_rc_column`, `test_m4_io_threads`).

## [0.3.0] - 2026-12-30

### Added
- **M3a K&C Release III Concrete Damage, Compaction EOS & Erosion (`--material kc`, `src/common/kc_concrete.hpp`, `src/common/dynain_io.hpp`)**: Three-surface (`yield / maximum / residual`) pressure-dependent concrete plasticity (`40.43 MPa` baseline), Willam-Warnke Lode-angle section, non-associative shear dilation, crack-band fracture-energy regularization (`wc = 25.4 mm`), 10-point tabulated compaction EOS, logarithmic volumetric & maximum principal strain erosion (`--voleps`, `--mxeps`), and 15-slot `*INITIAL_STRESS_SOLID` (`NHISV=8, IVEFLG=1`) ASCII `dynain` import/export (`--load-dynain`, `--save-dynain`), verified within `0.006%–3.2%` of LS-DYNA R12 across uniaxial compression, uniaxial tension, hydrostatic compaction (`567.25 MPa`), and `10 MPa` triaxial compression (`test_m3a_concrete`).
- **M3b 6-DOF 4-IP Hughes-Liu Rebar Beams & Immersed CBIS Coupling (`src/common/beam_hl.hpp`, `src/common/cbis.hpp`)**: Corotational 4-fiber circular Hughes-Liu bending beam with exact axial-shear backward-Euler mixed-hardening J2 return mapping, 60-field `*INITIAL_STRESS_BEAM` import, and mass-weighted immersed Beam-in-Solid (`CBIS`) momentum projection with permanent host-erosion unbinding (`test_m3b_beam_cbis`).
- **M3c `RZ`-Free Rigid-Plate Frictional Contact, Global Controls & Coupled Restart (`src/common/rigid_contact.hpp`, `src/common/structural_*.hpp`)**: 2D-bucketed two-way `SOFT=1` penalty contact with Coulomb stick-slip friction, dynamic inner-face exposure on erosion, `RZ` eccentric plate rotation dynamics, time-dependent global mass damping, physical gravity body loads, selective element mass scaling (`DT2MS`), material cross-section force cuts, and `0.0` bit-exact coupled binary checkpoint/restart on CPU and CUDA (`test_m3c_contact_controls`).

## [0.2.0] - 2026-12-30

### Added
- **OpenExplicit Open-Source Release**: Portable cross-platform CMake build (`openexplicit` CLI + `namespace openexplicit` C++ API) supporting Linux, macOS (`x86_64` & Apple Silicon `ARM64`), and Windows (`MSVC`) with automatic CUDA detection (`CMAKE_CUDA_ARCHITECTURES=native`) and zero-dependency pure CPU fallback.
- **Mixed-Hardening J2 Elastoplasticity (`--material j2`)**: Rate-independent isotropic + kinematic hardening (`0 <= beta <= 1`, benchmarked against LS-DYNA R12 `*MAT_PLASTIC_KINEMATIC` within `0.0042%` reaction force and `0.00046%` axial stress), objective Jaumann rate updates for stress and 6-component deviatoric backstress, exact finite-rotation spin integration, and monotonic/cyclic quintic displacement profiles.
- **Bit-Exact Binary Checkpoint / Restart (`--save-ckpt` / `--load-ckpt`)**: Compact little-endian SoA snapshots with topology/setup hashes, 64-bit `FNV-1a` integrity footer, bitwise-identical (`0.0` error) cold restart in `CPU` and `CUDA Gather` modes, and cross-mode `Gather ↔ Atomic` restart conversion.
- **Verification & Tooling**: `test_m2_j2_restart` CTest suite and `tools/gen_m2_lsdyna_deck.py`.

## [0.1.0] - 2026-12-30

### Added
- **Explicit Updated-Lagrangian Hex8 Core**: Exact-volume 1-point trilinear hexahedral element, 4-mode Flanagan-Belytschko stiffness hourglass control, linear/quadratic bulk viscosity, and variable-step central-difference time integration.
- **Large-Coordinate `FP32` Shift Invariance**: Reference/displacement `X0 + u` split with `FP64` step clock, boundary evaluation, and energy reductions, eliminating `FP32` ULP stagnation at meter-scale coordinates.
- **CPU & Full-Resident CUDA Backends**: Shared physics headers with deterministic CSR `Gather` and high-throughput `Atomic` nodal assembly (`0.530 ns/zone-cycle` / `8.10 s` end-to-end on 625,000 Hex8 elements over 23,305 steps on a 180 W RTX 4080).
- **Verification & Tooling**: `test_hex8_unit`, `test_m1_bar_5k`, and `tools/gen_m1_lsdyna_deck.py`.
