# Changelog

All notable changes to **OpenExplicit** are documented in this file.

## [3.0.0] - 2027-01-01

### M23 · OpenExplicit Desktop engineering workstation

- Added a [native WebGL2 viewport](desktop/src/components/WebGL3DViewport.tsx) for VTU, d3plot, d3eigv and CFL inspection. It draws double-sided shaded surfaces, beams, masses and optional edges with depth testing. A color-ID framebuffer picks the visible element and its field value. Orbit, pan, zoom, Home and four standard views work in both WebGL2 and Canvas 2D. No 3D package was added.
- The two Rust preview commands accept optional `maxFaces` and `includeVolumes`. WebGL2 requests 150,000 logical faces. Existing clients retain the 18,000 default. Pinned cells survive surface sampling. X/Y/Z cuts intersect solid edges on demand, with a visible surface-only warning above 250,000 solids.
- Physical coordinates stay at **1×**. Only normalized modes have an amplitude control. Manual limits disclose both the displayed and true unfiltered ranges. The [transparent PNG export](desktop/src-tauri/src/png_export.rs) re-renders at 2× or 4× with ticks, field, units and scale.
- [Template Studio](desktop/src/templates.ts) generates solid concrete column, cantilever or box girder, Taylor rod, lead-rubber bearing, heated column and Riks decks. Beam and Riks cases support both keyword and Abaqus input. Bilingual validation, counts, backend hints and card preview precede saving in an isolated directory, queue insertion and automatic keyword and mesh checks.
- [Native integration tests](desktop/src-tauri/src/templates.rs) run the production generator, preflight, export an initial VTU and solve all 24 default option combinations through the CLI. Added coverage for large eroded meshes, section topology, CPU and framebuffer picking, true scale and legend disclosure.
- Aligned the CLI, Desktop, citation metadata and Python SDK at 3.0.0. The release matrix retains Windows x64 MSI, macOS arm64 DMG and Linux x64 AppImage/DEB targets. See the [workstation guide](desktop/README.md) and [model assumptions](STRUCTURAL.md#m23-engineering-workstation).

## [2.8.0] - 2027-01-01

### M22

- [Abaqus](src/io/abaqus_reader.hpp) accepts static preload followed by explicit motion, prestressed frequency extraction or Riks continuation. Added direct rubber coefficients, face and node surfaces, ties, frictional contact, isotropic thermal properties and temperature fields.
- Added global and part Rayleigh damping, a damped explicit stability limit and the Newmark velocity tangent. [Spectral analysis](src/implicit/spectral_solver.hpp) provides SRSS and CQC envelopes, physical-scale VTU and modal or direct complex FRF sweeps.
- [CUDA Gather](src/gpu/structural_gpu.cu) shares dyadic tier selection and interface corrections with CPU. Desktop exposes ratios 2–16 for eligible CUDA models. The plugin entry table keeps the same signatures. Rebuild the loader and plugin together for the updated C++ model layout (ABI 3).
- Added a [rubber bearing](examples/m22_abaqus_multistep_contact.inp), a [two-storey seismic model](examples/m22_seismic_frame_rsa.k), a [spectrum](examples/m22_design_spectrum.csv) and [M22 regression tests](tests/test_m22_abaqus_seismic_gpu_subcycle.cpp).

## [2.6.0] - 2027-01-01

### M21

- [Five measured R12 references](tests/data/r12_m13_m15_refs.json) cover Taylor impact, pile–soil interaction, a lead-rubber bearing, composite impact and thermal expansion. [CTest](tests/test_m21_metal_v2_r12.cpp) preflights the five decks and checks twelve CPU FP64 results on every platform.
- Updated the M13 and M14 input cards for R12, added the [thermal bar](examples/m15_thermal_bar.k) and classified `*DATABASE_TPRINT` as compatibility metadata.
- [Metal GPU v2](STRUCTURAL.md#m21-r12-regression-and-metal-v2) adds CSCM, mixed Hex8/Tet4/Wedge6 solids, nodal pressure projection and resident surface loads. The [CSCM panel](examples/m21_cscm_conwep.k) exercises oblique ConWep loading and structural output.
- AppleClang can run the embedded kernels without a device. Set `OPENEXPLICIT_REQUIRE_METAL=1` for native GPU acceptance. The M17 performance figures below describe v2.1.0.

## [2.5.0] - 2027-01-01

### Added

- [Desktop](desktop/README.md) indexes SP and DP `d3plot` and `d3eigv` families, plays physical frames at 1× and animates a selected normalized eigenmode. VTU and binary previews share face extraction, erosion filtering and explicit color-limit disclosures.
- Curve Compare reads native CSV, numeric CSV/TSV and four LS-DYNA ASCII histories. It aligns samples, overlays curves and residuals, and exports metrics to CSV and plots to SVG.
- DOE sweep creates isolated keyword or Abaqus decks, queues them for preflight and writes a summary with parameter values, job status and final telemetry.
- [pyopenexplicit 2.5.0](python/README.md) provides a Python 3.9+ standard-library interface to the CLI, native structural and LSDA readers, parallel sweeps and the [same comparison metrics](STRUCTURAL.md#m20-post-processing-and-automation). NumPy and h5py enable optional dataset exports. CTest runs `test_m20_pyopenexplicit` when a compatible interpreter is present.

## [2.3.0] - 2027-01-01

### Added

- [Crisfield continuation](STRUCTURAL.md#proportional-static-continuation) with NSOLVR 9 and 6, Abaqus `*STATIC, RIKS`, `--arc-length [DL0]`, `--max-load-factor LPF` and load-factor histories. The [M19 test](tests/test_m19_riks_subcycling_audit.cpp) follows the two folds of a Mises truss and post-peak softening of a J2 column.
- [CPU Gather subcycling](STRUCTURAL.md#explicit-cpu-multi-rate-stepping) with `--subcycle [N]`, tier statistics and an optional [Desktop](desktop/README.md) control. Checkpoint v6 uses optional ARC1 and SUB1 records.
- A [controlled Case 09 comparison](STRUCTURAL.md#m19-case-09-physical-audit) separates the effect of the contact formulation from mesh, rate and fracture-energy sensitivity. The R12 force time series remains unavailable.

### Changed

- [CUDA multiphysics](STRUCTURAL.md#explicit-cuda-coupling) uses persistent active scalar fields, device-side heat and Biot updates, batches of up to 64 local steps and cached diffusion matrix products. Rebuild the CLI and plugin together for ABI 2.
- The [release job](.github/workflows/release.yml) builds `75-real;80-real;89` with two NVCC threads and two build jobs. CI compiles the M19 CUDA test branch on 12.1 and 12.8.

## [2.2.0] - 2027-01-01

### Added

- [M18](STRUCTURAL.md#m18-mesh-import-and-cfl-diagnostics) imports single-step Abaqus input and Gmsh ASCII 2.2/4.1 with native C++17 readers. Preflight adds `deck_format` to the existing JSON. Solving a Gmsh mesh requires explicit [JSON bindings](GMSH.md).
- `--mesh-quality` reports geometry warnings, CFL quantiles, ten limiting elements and negative DT2MS estimates for 1% and 5% added mass. `--export-initial-vtu` writes the 1× mesh and three diagnostic arrays.
- [Desktop](desktop/README.md) accepts all three formats and reserves preview faces for the selected bottlenecks, including interior elements.
- [M18 tests](tests/test_m18_abaqus_gmsh_quality.cpp) compare static, modal and elastoplastic results against equivalent LS-DYNA inputs and check analytical mass scaling, inverted cells and raw VTU data.

## [2.1.0] - 2027-01-01

### Added

- [M17](STRUCTURAL.md#m17-apple-silicon-metal) adds a native macOS Metal backend for FP32 explicit Hex8 bars and solid decks. It supports reduced and full integration, elastic, mixed-hardening J2 and K&C materials, Gather and Atomic assembly, and FP32 checkpoint exchange with CPU.
- Hardware inventory includes Metal devices and their recommended working sets. [Desktop](desktop/README.md) selects Apple GPU with FP32 locked.
- [Metal tests](tests/test_m17_metal_gpu.cpp) cover backend selection, unsupported decks, numerical comparisons, restart and a 100,000-element benchmark. Set `OPENEXPLICIT_REQUIRE_METAL=1` to require a live GPU.
- Verified on real **Apple M5** hardware (`OPENEXPLICIT_REQUIRE_METAL=1`, `12,124 MiB` recommended Metal working set): `100,000` Hex8 × `500` steps (`FP32`, wall time including setup) achieves **`6.47 ns/zone-cycle`** (`5.14×` vs 10-thread Apple M5 CPU `33.27 ns/zone-cycle`) for Elastic Atomic and **`7.32 ns/zone-cycle`** (`5.03×` vs `36.82 ns/zone-cycle`) for J2 Plasticity Atomic, with bit-identical `+3 m`/`+100 m` Gather translation and Metal↔CPU FP32 checkpoint exchange.

### Changed

- The default backend remains CPU. `--backend gpu` prefers CUDA and then Metal. `--backend cuda` and `--backend metal` request a specific backend. `--backend auto` allows CPU fallback.
- macOS builds enable Metal by default. `-DOPENEXPLICIT_ENABLE_METAL=OFF` omits the Objective-C++ target and framework links.

## [2.0.0] - 2027-01-01

### Added

- [OpenExplicit Desktop](desktop/README.md) provides a bilingual Tauri v2 queue, source-level preflight, CPU/GPU/SSH configuration, uPlot telemetry, control commands and searchable logs. Solver processes run in separate output directories.
- The built-in Canvas preview reads uncompressed binary VTU frames at true 1× deformation. Artifacts can be opened externally or used for a dynain stage. The dump wizard generates an LS-DYNA extraction deck and script for a licensed matching installation.
- [Hardware inspection and deck estimates](STRUCTURAL.md#m16-portable-backend-and-inspection) add `--detect-hardware`, `--peek-lines`, grouped mesh counts and three memory estimates. Bare `--json` prints a preflight report on stdout.
- [Release automation](.github/workflows/release.yml) stages native installers, portable CLI archives, CUDA modules and SHA256SUMS.txt for Windows x64, Linux x64 and macOS arm64.

### Changed

- Portable builds enable `OPENEXPLICIT_DYNAMIC_CUDA_PLUGIN`. Driver and compatible module discovery happen at runtime. Unavailable GPU backends fall back to CPU before solving. The default CMake build keeps direct linkage for CUDA tests.
- Existing `--check-deck FILE --json PATH` output fields and 0/1/2 exit codes remain supported. The solver's model, checkpoint and VTU layouts are unchanged.

## [1.9.0] - 2027-01-01

### Added

- [M15 solid multiphysics](STRUCTURAL.md#m15-solid-multiphysics) adds transient heat conduction, convection, radiation, thermal strain, temperature-dependent material response and plastic heat generation.
- Saturated solids use Biot effective stress, anisotropic Darcy flow and implicit fluid storage. Static consolidation includes pressure feedback in the mechanical tangent. Explicit steps account for the fast undrained wave in the CFL limit.
- The [fire column](examples/m15_fire_column.k) and [consolidation column](examples/m15_terzaghi_consolidation.k) run through the CLI. [M15 verification](tests/test_m15_multiphysics.cpp) includes Fourier and Terzaghi series, thermal stress, plastic work, pushdown, modal response, a saturated impulse and restart checks.

### Changed

- Both backends reuse M12 sparse solvers. Coupled CUDA cycles exchange the fields needed for the scalar solves. Mechanical-only runs retain their device batching and allocate no scalar field buffers.
- Structural v6 checkpoints carry an optional MPX1 block. VTU/PVD add nodal temperature and pressure. Native d3plot supports IT=1. GLSTAT sampling drives `thout.csv`, ASCII `thout` and `poreout.csv`.

## [1.7.0] - 2026-12-31

### Added

- Finite-strain Mooney–Rivlin and one- to eight-term Ogden materials for solids and plane-stress shells, with a spatial elastic tangent for M12.
- Crushable and low-density foams with tabulated loading, unloading and damping. Orthogonal brittle cracking with fracture energy, compression and closure.
- Up to 16 orthotropic shell plies with material angles, thickness integration, mode-specific failure and all-ply erosion.
- [Cyclic bearing](examples/m14_lrb_rubber.k) and [CFRP impact](examples/m14_cfrp_impact.k) decks and an [M14 regression suite](tests/test_m14_hyper_foam_composite.cpp).

### Changed

- Extended the shared CPU/CUDA material dispatch, keyword preflight, structural checkpoint v6, dynain and physical-scale output. HistoryPool keeps its nine-word descriptor and allocates only the fields required by the model.
- See the [M14 card reference](STRUCTURAL.md#m14-finite-strain-and-layered-shells) for supported inputs, finite compressibility and numerical validation limits.

## [1.5.0] - 2026-12-31

### Added

- **M13 materials**. Johnson–Cook strength, adiabatic heating, triaxiality-dependent fracture and tensile spall for solids, shells and beams. Soil and Foam, Mohr–Coulomb, Drucker–Prager and Geologic Cap for 3D solids.
- **Independent solid pressure laws**. Field 4 of `*PART` selects linear polynomial, Grüneisen or tabulated compaction by EOSID. Preflight checks card data and references. Implicit and modal assembly use elastic predictors with the EOS bulk modulus.
- **Verification**. [Taylor impact](examples/m13_taylor_jc.k), [pile–soil interaction](examples/m13_geotech_ssi.k), eroding plate contact, analytical returns, mixed element and restart checks in [test_m13_eos_jc_geotech](tests/test_m13_eos_jc_geotech.cpp). See [measurements and scope](STRUCTURAL.md#m13-verification).
- Verified with **0 warnings** across macOS AppleClang Release (`17/17` CTest + ASan/UBSan), Ubuntu `g++ 13.3` (`-Wall -Wextra -Wpedantic -Werror`), and Windows `MSVC 14.38 /W4` + `NVCC 12.1 sm_89` on NVIDIA RTX 4080 (`FP64`/`FP32` CPU↔CUDA 6-digit exact parity across Taylor impact, 88-cell plate perforation, and pile–soil SSI).

### Changed

- The CPU and CUDA structural paths share strength, pressure and failure routines. A column-oriented history pool allocates fields only for active materials and equations of state. Legacy integration-point sizes are unchanged.
- Structural checkpoint v6 supports an optional extended history block. The dynain reader and writer preserve the new fields. VTU, d3plot and CLI JSON expose plastic strain and Johnson–Cook damage or temperature as applicable.

## [1.3.0] - 2026-12-31

### Added

- [M12](STRUCTURAL.md#m12-implicit-analysis-and-phase-transfer) adds six implicit control cards, static Newton and BFGS steps, Newmark and HHT dynamics, automatic step control, sparse LDLᵀ and block-preconditioned PCG with optional CUDA matrix products.
- Block shift-invert Lanczos computes vibration modes and linear buckling factors. The CLI adds `--implicit-solver`, `--eigout`, `--d3eigv` and `--post-modal`. Histories and normalized mode shapes use 1× coordinates.
- Switch curves transfer the live structural state between implicit and explicit integration. Structural checkpoint v6 records the active phase and dynamic history and reads v5. The discrete element family adds S03, S06 and S07.
- The [M12 regression](tests/test_m12_implicit_modal_state.cpp) includes R12 cantilever references, a CSCM impact sequence and mixed-domain checks. The M5 and M6 preflight rejection fixtures now use `*CONTROL_IMPLICIT_SOLVER` because `*CONTROL_IMPLICIT_GENERAL` is supported.
- Verified on AppleClang Release (`16/16` CTest + ASan/UBSan), Ubuntu `g++ 13.3` (`-Wall -Wextra -Wpedantic -Werror`), and NVIDIA RTX 4080 (`MSVC 14.38 /W4` + `NVCC 12.1 sm_89`, **0 warnings**, GPU PCG parity passing); generated `d3eigv` opened directly in **ParaView 6.2.0 (`vtkLSDynaReader`, `RC=0`, `10` modes, `f1=92.4704 Hz`, `f10=2590.1553 Hz`)**.

## [1.1.0] - 2026-12-31

### Added

- M11 adds C++17 readers and writers for structural `d3plot` families and LSDA `binout`, eight [ASCII databases](STRUCTURAL.md#m11-native-output-and-dynamic-restart) and a concise `d3hsp`. Plot word size is independent of solver precision. PVD, VTU and CSV can run alongside native output.
- `--save-restart-deck DIR` packages topology, deformed coordinates, velocities, stress histories and erosion for a new stage. The [impact regression](tests/m11_restart.hpp) measures kinetic energy, both momenta and force continuity during contact. Direct continuation in double-precision LS-DYNA R12 (`lsdyna_mpp_dp_msmpi.exe i=continue_in_lsdyna.k`) reaches `Normal termination` on both the mixed solid/shell/beam/cable/rigid `m11_ref.k` transfer (Stage-1 GPU end KE `149.788 J` → Stage-2 R12 start KE `149.788 J`, `0.00%` difference) and `case12` with CSCM concrete damage and 8 eroded solids (`*DELETE_ELEMENT_SOLID`).
- Generated SP and DP `d3plot` families (mixed domains and eroding solids) were opened directly in ParaView 6.2.0 (`vtkLSDynaReader`, `RC=0`, automatic eroded-cell hiding) and validated with an independent Python `d3plot` reader.
- `--ipc-jsonl` streams progress. `--control-file` accepts pause, resume, checkpoint, plot, restart export and graceful stop at completed steps or CUDA batch boundaries.
- [M11 tests](tests/test_m11_lsdyna_io_restart.cpp) read authentic R12.1-190 fixtures when available. CI exercises the new CLI and links the CUDA test paths.

### Fixed

- The CSCM return map now caps each irreversible damage increment at 0.1 across a physical step, including when the plastic update subdivides that step. The [Case 09 and 12 audit](STRUCTURAL.md#m11-impact-audit) records the original and corrected trajectories. Case 09's discrepancy remains open. In Case 12 the projectile is already clear when the first interior faces appear. The decks, contact parameters and M10 tolerances are unchanged.

## [1.0.0] - 2026-12-31

### Added

- M10 ships a [Python 3 deck generator](tools/gen_v1_validation_matrix.py), the SCNet reference data and [CTest coverage](tests/test_m10_v1_validation.cpp) for 12 cross-domain engineering cases. A build without Python runs the inline gyroscope subset.
- The [keyword manual](STRUCTURAL.md) lists accepted spellings, card fields, element formulations, compatibility exclusions and `--check-deck` exit codes.
- CPU CI preflights all 12 decks, checks VTU/PVD frames and eight CSV histories, and reimports `dynain`. CUDA CI links M9 and M10. CUDA numerical comparisons run when a device is present.

### Fixed

- CBIS now projects relative slip at the embedded point to preserve compatible motion. CSCM uses a peak compression energy floor for ductile damage initiation. Reduced CSCM bricks release stored hourglass forces as damage increases.
- Preflight now rejects unknown `*DATABASE_HISTORY_` suffixes. M9 beam integration rules, shell layer ordering and solid NHISV 0/1 input remain supported.

### M10 measurements

The [SCNet Kunshan reference](tests/data/scnet_r12_12cases.json) comes from 16-core SMP LS-DYNA R12.1-190. OpenExplicit v1.0.0 measurements cover four-thread CPU (AppleClang Release) and NVIDIA RTX 4080 CUDA (NVCC 12.1 `sm_89` / MSVC 14.38 Release) with Gather assembly, unchanged decks and deck-defined database intervals. ME sums simultaneous kinetic and internal energies. KE denotes kinetic energy and IE denotes final internal energy.

| ID | Case | Observable | SCNet R12 | CPU FP64 | CUDA FP64 | CUDA FP32 |
|---|---|---|---:|---:|---:|---:|
| 01 | Elastic wave, NRB | ME peak → end (J) | 0.252784 → 0.009884 | 0.253360 → 0.019358 | 0.253360 → 0.019358 | 0.253360 → 0.019358 |
| 02 | Cyclic J2, 8-point Hex8 | Fy min / max (kN), IE (J) | −518.35 / +530.89, 4288.66 | −518.36 / +531.04, 4288.71 | −518.36 / +531.04, 4288.71 | −518.36 / +531.04, 4288.71 |
| 03 | Tet4 cantilever, ELFORM 13 | Fx end (kN), IE (J) | −48.057, 454.59 | −48.176, 454.58 | −48.176, 454.58 | −48.176, 454.58 |
| 04 | Merged L-shaped gyro | KE end (J) | 18.6361 | 18.3167 | 18.3167 | 18.3167 |
| 05 | Steel slab, BLAST 1 | uz min (mm), Fz peak (kN), IE (kJ) | −66.37, 4055.0, 64.34 | −65.87, 3660.4, 61.47 | −65.87, 3660.4, 61.47 | −65.87, 3660.4, 61.47 |
| 06 | RC column, BLAST 2 | uz min (mm), Fz peak (kN), IE (J) | −5.316, 952.47, 1401.2 | −4.612, 1036.05, 1354.4 | −4.664, 1036.05, 1352.5 | −4.530, 1036.05, 1358.0 |
| 07 | Crater pushdown | P peak (kN), θz (rad), rebar (kN) | 771.52, −0.01354, 337.5 | 830.80, −0.01108, 329.44 | 830.80, −0.01108, 329.44 | 830.84, −0.01110, 329.63 |
| 08 | Prestressed box girder | Fz end (kN), IE (J), T₅₀₀₁ / T₅₀₀₂ (kN) | 317.23, 2355.0, 74.65 / 71.80 | 329.32, 2412.8, 76.40 / 75.81 | 329.32, 2412.8, 76.40 / 75.81 | 329.32, 2412.8, 76.40 / 75.81 |
| 09 | RC beam drop hammer | uz min (mm), vz end (m/s), Fz peak (kN) | −9.029, +1.189, 653.96 | −6.615, +1.048, 526.28 | −6.639, +0.987, 526.28 | −6.634, +1.149, 526.28 |
| 10 | Tube crush and `dynain` | Fz peak (kN), IE (J), IE / 24 mm (kN) | 389.22, 5049.9, 210.41 | 362.21, 5267.0, 219.46 | 361.02, 4726.5, 196.94 | 362.08, 4581.4, 190.89 |
| 11 | Isolated portal frame | KE initial (J), ux₁ max (mm), Fx peak (kN) | 3783.66, 45.248, 136.71 | 3783.66, 45.319, 136.67 | 3783.66, 45.319, 136.67 | 3783.66, 45.319, 136.67 |
| 12 | Projectile and eroding slab | KE peak → end (J) | 2219.8 → 819.96 | 2119.5 → 143.89 | 2119.5 → 143.89 | 2119.5 → 143.79 |

The supplied validation notes give the case 07 rebar reference and approximate 11 translations at 40 ms. Both CPU and CUDA in both precisions give 41.25 and 43.02 mm for nodes 1 and 17 (reference ≈41 and ≈43 mm). The JSON field `ux_end_mm=0` for 11 comes from the rotation table and is excluded. For 12 the R12 starting entry is a peak. OpenExplicit's initial and peak energies both equal 2119.5 J.

**Limits of the comparison.** In 09 the hammer rebounds on both CPU and CUDA with 10-digit identical primary impact force (`526.277 kN`), while midspan deflection magnitude is about 27% below R12 and late-time CSCM fracture chatter spreads residual rebound velocity across math libraries (`+0.99`–`+1.50 m/s`, reversal `Δv = 6.99–7.50 m/s`). In 10 thin-walled buckling bifurcation separates final internal energy across precisions and platforms (`4581.4`–`5267.0 J`). In 12 all backends delete eight cells and expose 20 interior faces; no force on a newly exposed face was recorded, so the energy drop cannot be attributed to renewed contact with the inner layer.

Verification covered all 14/14 tests on AppleClang 21 (Release `17.46 s` for M10, ASan+UBSan, and TSan), Ubuntu GCC 13 (`-Wall -Wextra -Wpedantic -Werror`), and full **15/15 CTest (`cuda_smoke` + M1–M10, 48 CPU/CUDA trajectories in `118.88 s`)** plus the `589 MB` `1,195,448`-element `D1_MirrorFull_W1p5` bridge pier (`0` blockers, `500` GPU `FP32 Atomic` steps in `6.02 s` / `10.06 ns/elem-cycle` / `963.2 MB` VRAM) on NVIDIA RTX 4080 (`sm_89`, CUDA 12.1, MSVC 14.38 `/W4`). TSan exceeds 120 s on the 24-trajectory matrix, so the hosted TSan CI job omits `test_m10_v1_validation` while ASan+UBSan and all Release jobs retain it.

See [measurement definitions, regression tolerances and reproduction steps](STRUCTURAL.md#m10-validation-matrix).

## [0.9.0] - 2026-12-31

### Added
- **Zero-Dependency Binary VTK XML `.vtu` & ParaView `.pvd` True `1×`-Scale Time-Series Exporter (`src/io/vtu_writer.hpp`, `src/io/output_writer.hpp`)**:
  - `--vtu PATH.vtu` and `--pvd PATH.pvd [--plot-dt DT | --plot-every N]` (honoring `*DATABASE_BINARY_D3PLOT` `DT`) emit `LittleEndian` `UInt64` raw `<AppendedData encoding="raw">` grids across mixed `Hex8` (`12`), `Wedge6` (`13`), `Tet4` (`10`), `Quad4` (`9`), `Tri3` (`5`), `Line` (`3` beams/trusses/cables/discrete), and rigid-body meshes (`6`), with selective GPU device-to-host field downloads only on active plot/database events.
  - Enforces strict **`1×` physical deformation coordinates (`X0 + 1.0 * u`)** in `Float64` (`FieldData/deformation_scale = 1.0`, `0.0` error in `FP64` and `6.7e-12 m` in translated `FP32`).
- **Standard LS-DYNA-Compatible Split Time-History CSV Databases (`--db-dir DIR [--db-dt DT]`, `src/io/database_writer.hpp`, `src/common/database_state.hpp`)**:
  - Independent or global interval scheduling for all eight SI tables: `glstat.csv` (`0.0022%` max energy-balance drift), `matsum.csv` (part kinetic/internal/hourglass energy, momentum & eroded count), `spcforc.csv` (support reactions & moments with non-double-counted `set_id=0`), `rcforc.csv` (equal-and-opposite slave/master interface forces), `rbdout.csv` (6-DOF rigid trajectories & wrenches), `nodout.csv` (`*DATABASE_HISTORY_NODE[_SET]`), `secforc.csv`, and `elout.csv` (`*DATABASE_HISTORY_{SOLID,BEAM,SHELL}`).
- **Full Coupled Bidirectional `dynain` Multi-Stage Exchange (`--save-dynain PATH` & `*INTERFACE_SPRINGBACK_LSDYNA`, `src/common/dynain_io.hpp`, `src/io/k_reader.hpp`)**:
  - Exports and re-imports deformed external `*NODE` (`I8 + 3E16.8`), `*DELETE_ELEMENT_{SOLID,BEAM,SHELL}`, multi-IP `*INITIAL_STRESS_SOLID` (`1/2/8` points across elastic, J2, `MAT_024`, K&C, and `CSCM`), `*INITIAL_STRESS_BEAM` (Hughes-Liu fibers, trusses & `MAT_071` cables with `RULE=1, NPTS=1`), and multi-layer `*INITIAL_STRESS_SHELL` (`3.0e-10` max relative Stage-1-to-Stage-2 equilibrium force jump and verified bidirectional `OpenExplicit <-> LS-DYNA R12` springback file exchange; `test_m9_vtu_databases_dynain`, [`examples/m9_impact.k`](examples/m9_impact.k)).

### Changed
- **Preflight & Output Step Alignment (`src/io/k_preprocessor.hpp`, `src/common/output_schedule.hpp`)**: Promoted `*DATABASE_{GLSTAT,MATSUM,SPCFORC,RCFORC,RBDOUT,NODOUT,SECFORC,ELOUT,BINARY_D3PLOT,HISTORY_*}` and `*INTERFACE_SPRINGBACK_LSDYNA` from `CompatIgnored` to `Supported`; time-controlled runs align steps cleanly to due plot/database boundaries while fixed-step (`--steps`) runs preserve their exact cycle grid.

## [0.8.0] - 2026-12-31

### Added
- **General 3D Multi-Body, Single-Surface, Eroding & Tied Contact Engine (`src/common/contact_3d.hpp`, `src/common/contact_geometry.hpp`, `src/common/contact_setup.hpp`, `src/common/contact_types.hpp`)**:
  - Preallocated zero-dependency 3D spatial-hash broad phase (with oversized-segment spill list) and bilinear `Quad4` Newton + constrained-edge / `Tri3` barycentric narrow-phase projection shared identically across multi-threaded CPU (`Gather` & `Atomic`) and full-resident CUDA GPU (`FP64` & `FP32`).
  - Supports `*CONTACT_[AUTOMATIC_]SURFACE_TO_SURFACE`, `*CONTACT_[AUTOMATIC_]NODES_TO_SURFACE`, `*CONTACT_AUTOMATIC_SINGLE_SURFACE` (one-ring topological self-exclusion with two-sided shell thickness offsets), `*CONTACT_ERODING_{SURFACE_TO_SURFACE,NODES_TO_SURFACE,SINGLE_SURFACE}` (device-resident live exterior facet orientation & exposure rebuild upon element deletion + `EROSOP` free-node retention), and `*CONTACT_TIED_{SURFACE_TO_SURFACE,NODES_TO_SURFACE,SHELL_EDGE_TO_SURFACE}` (`0.66%` vs LS-DYNA R12 across non-matching `2×2` to `3×3` shear interfaces).
  - `SOFT=0` bulk-modulus/area penalty (with dissimilar-modulus geometric-to-arithmetic scaling) and `SOFT=1` nodal-mass stability penalty (`0.45 m_eff / dt^2` CFL cap), velocity-dependent Coulomb stick-slip friction (`mu = FD + (FS - FD) exp(-DC |vt|)` + `VC` shear limit; `0.28%` vs R12 tangential momentum transfer), `VDC` critical viscous damping, `BT/DT` birth-death gating, reciprocal-basis gap-couple moment balance (`< 1e-10` linear & angular momentum drift), and 6-DOF rigid-body contact wrench coupling (`3.3%` vs R12 eroding striker deceleration).
- **Per-Interface Contact Resultants & Checkpoint v5 (`src/common/structural_checkpoint.hpp`, `apps/fhy_gpufem_bench.cpp`)**: Reports per-interface world-frame `(Fx, Fy, Fz)` time histories (`contact_k_fx_n`), componentwise absolute peaks, and interior-face erosion exposure flags; checkpoint v5 persists tangential friction springs, active host facets, and rigid contact wrenches while retaining v1–v4 read compatibility (`test_m8_contact_3d`, [`examples/m8_oblique_drop.k`](examples/m8_oblique_drop.k)).

### Changed
- **Automatic Platen vs General 3D Contact Routing (`src/io/k_reader.hpp`)**: Preserves the legacy M3c `+Y` platen fast path for single-platen `+Y` solid pushdown models (`test_m3c`, `test_m3d`, `MirrorFull`) while routing general 3D rigid-deformable impactors, multi-interface decks, shells, beams/trusses/cables, self-contact, eroding contact, and tied contact to the 3D engine; accepts `*INTERFACE_SPRINGBACK_LSDYNA` in deck preflight.

## [0.7.0] - 2026-12-31

### Added
- **4-Node Belytschko-Tsay (`ELFORM=2`) & 3-Node `C0` (`ELFORM=4`) Mindlin-Reissner Shells (`src/common/shell.hpp`)**: Corotational mid-surface frame with signed warping-arm velocity/moment projection (passing MacNeal-Harder `36×3` twisted-ribbon and warped Kirchhoff bending patch tests), `NIP = 2..9` Gauss/Lobatto through-thickness plane-stress ($\sigma_{zz}=0$) integration for `*MAT_001`, `*MAT_003`, and rate-sensitive `*MAT_024` (with `FS`/`FAIL` layer & element deletion), projected stiffness/viscous hourglass stabilization (`IHQ=1..4`), drill-rotation stabilization, and follower `*LOAD_SEGMENT[_SET]` + ConWep `*LOAD_BLAST_SEGMENT[_SET]` loads directly on shell faces (`3.1%–3.5%` vs LS-DYNA R12 on cantilever bending).
- **General Beam Cross-Sections, 3D Trusses (`ELFORM=3`) & Prestressed Tension-Only Cables (`ELFORM=6` + `*MAT_071`, `src/common/beam_hl.hpp`)**: Rectangular (`CST=0` multi-fiber Gauss/Lobatto/quadrant-composite), tubular/pipe (`CST=1`), resultant (`ELFORM=2`), and `*INTEGRATION_BEAM` I-section/box-section Hughes-Liu beams (`3.35%` vs R12); `ELFORM=3` elastoplastic 3D trusses (`0.03%` vs R12); and `ELFORM=6` `*MAT_CABLE_DISCRETE_BEAM` (`*MAT_071`) tension-only prestressed strands (`F0`, `TRAMP`, `LCID`, supporting standard R12 `VOL` in Field 1 and `CA` in Field 4; `0.64%` vs R12 in extension and exact `0.0 N` when slack).
- **Discrete Springs, Viscous Dampers & Point Masses (`src/common/discrete.hpp`)**: Coaxial (`DRO=0`) and global-axis (`DRO=1..3`, including zero-length coincident isolator nodes) `*ELEMENT_DISCRETE` + `*SECTION_DISCRETE` supporting `*MAT_SPRING_ELASTIC` (`S01`), `*MAT_DAMPER_VISCOUS` (`S02`), `*MAT_SPRING_NONLINEAR_ELASTIC` (`S04`), `*MAT_DAMPER_NONLINEAR_VISCOUS` (`S05`), and `*MAT_SPRING_INELASTIC` (`S08`), plus `*ELEMENT_MASS[_NODE_SET]` (`0.007%–0.026%` vs `DT = 5 µs` LS-DYNA R12 on damped SDOF and `0.115%` peak isolator drift on a base-isolated steel braced portal frame).
- **Unified Shared-NID 6-DOF Coupling, VTK Shell Topologies & Checkpoint v4 (`src/common/structural_setup.hpp`, `src/io/vtk_writer.hpp`, `src/common/structural_checkpoint.hpp`)**: Automatic `SharedNode` force/mass/inertia coupling across solids, shells, beams, cables, trusses, discrete elements, point masses, and 6-DOF rigid bodies / `CNRB`s; `1×`-scale `VTK_QUAD` (`9`), `VTK_TRIANGLE` (`5`), `VTK_LINE` (`3`), and rigid `VTK_VERTEX` (`1`) export; backward-compatible v4 checkpoints (`test_m7_shells_cables_discrete`, [`examples/m7_mixed.k`](examples/m7_mixed.k), [`examples/m7_sdof.k`](examples/m7_sdof.k)).

## [0.6.0] - 2026-12-31

### Added
- **Rate-Dependent Steel & Concrete Constitutive Suite (`src/common/dynamic_strength.hpp`, `src/common/cscm.hpp`, `src/common/j2.hpp`, `src/common/beam_hl.hpp`, `src/common/kc_concrete.hpp`)**:
  - `*MAT_PIECEWISE_LINEAR_PLASTICITY` (`*MAT_024`): Tabular `LCSS` or inline 8-point `(EPS, ES)` stress-plastic-strain hardening, Cowper-Symonds `(C, P)` or tabular `LCSR` strain-rate scaling (`1.5%–1.8%` vs LS-DYNA R12 at `2/s` and `250/s`), and equivalent plastic strain failure (`FAIL` / `FS`) across both 3D solids and Hughes-Liu rebar fibers.
  - `*MAT_PLASTIC_KINEMATIC` (`*MAT_003`): Extended with Cowper-Symonds `SRC/SRP` strain-rate scaling (`0.87%–2.3%` vs R12) and `FS` failure strain.
  - `*MAT_CONCRETE_DAMAGE_REL3` (`*MAT_072R3`): Added `LCRATE` dynamic increase factor (`DIF`) curves with separate tensile/compressive strain-rate branches.
  - `*MAT_CSCM` / `*MAT_CSCM_CONCRETE` (`*MAT_159`): Full Continuous Surface Cap Model with FHWA auto-parameter generation from `(FPC, DAGG, UNITS)` (`30–55 MPa`) and explicit 7-card input, TXC/TOR/TXE Lode-angle shear surface, moving cap hardening, crack-band brittle/ductile fracture-energy softening, and `IRATE=1` Duvaut-Lions viscoplasticity (verified within `0.41%–2.5%` of R12 on single-element paths and `2.27%` peak mid-span deflection on a 3D coupled `1,080`-CSCM + `116`-MAT_024 rebar RC column under `15 kg` TNT airblast).
- **ConWep Airblast, Transient Surface/Nodal Loads, Initial Velocities & Non-Reflecting Boundaries (`src/common/conwep_blast.hpp`, `src/common/surface_load.hpp`)**:
  - `*LOAD_BLAST_ENHANCED` + `*LOAD_BLAST_SEGMENT[_SET]`: Stationary hemispherical surface burst (`BLAST=1`, Swisdak / UFC 3-340-02 polynomials) and spherical free-air burst (`BLAST=2`, Kingery-Bulmash / ARL-TR-1310 90-point log-grid) with Friedlander decay and Slavik oblique-incidence blending (`0.015%–0.40%` pressure and impulse agreement with R12 at `0°` and `45°`).
  - `*LOAD_SEGMENT[_SET]` transient follower pressure, `*LOAD_NODE_{POINT,SET}` force/moment excitations, `*INITIAL_VELOCITY[_NODE|_GENERATION]` (translational + rigid/deformable angular velocity fields with `*DEFINE_BOX` & `NSIDEX`), and `*BOUNDARY_NON_REFLECTING` Lysmer-Kuhlemeyer impedance dampers (`>99.9%` 1D elastic wave energy absorption).
- **Multi-Criterion Solid Erosion & Checkpoint v3 (`src/common/erosion.hpp`, `src/common/structural_checkpoint.hpp`)**: Simultaneous `NCS` and multi-IP `NUMFIP` failure counting across `MXPRES`, `MNPRES`, `SIGP1`, `SIGVM`, `MXEPS`, `MNEPS`, `EFFEPS`, `VOLEPS`, `EPSSH`, and `FAILTM`; checkpoint v3 preserves blast pulse tables and latched integration-point failures while retaining backward read compatibility with v1 and v2 checkpoints (`test_m6_dynamic_blast`, [`examples/m6_rc_panel.k`](examples/m6_rc_panel.k)).

## [0.5.0] - 2026-12-31

### Added
- **Recursive Deck Preprocessor & Fail-Closed Preflight (`--check-deck`, `src/io/k_preprocessor.hpp`, `src/io/k_reader.hpp`)**: Supports nested `*INCLUDE`, `*INCLUDE_PATH`, `*INCLUDE_PATH_RELATIVE` (with include-cycle rejection), global and file-scoped `*PARAMETER[_LOCAL]` and `*PARAMETER_EXPRESSION[_LOCAL]` (`+ - * / ** ^`, trig, `atan2`, `sqrt`, `abs`, `exp`, `log`, `min`, `max`, and fixed-width `&name` / `&-name` column substitution), `*DELETE_PART`, `*DELETE_ELEMENT_SOLID`, and `*DELETE_ELEMENT_BEAM`. `openexplicit --check-deck PATH [--json REPORT.json]` audits every keyword and `ELFORM` (`0` = supported, `2` = unsupported physics blocker with exact file/line/reason, `1` = syntax/I/O error); `load_k_deck` enforces fail-closed rejection on any unsupported physics card.
- **Multi-Part / Multi-Material Solid Domain, Mixed Topologies & Anti-Locking `Tet4` (`src/common/mixed_solid.hpp`, `src/common/nodal_pressure.hpp`)**: Per-element material table (`solid_materials` + `solid_material_id`) mixing `*MAT_ELASTIC`, `*MAT_PLASTIC_KINEMATIC`, and arbitrary-strength `*MAT_CONCRETE_DAMAGE_REL3` parts in one model; full support for `ELFORM=1` (`Hex8_1Pt` + stiffness hourglass), `ELFORM=2` (`Hex8_8Pt` selective-reduced center dilatation), `ELFORM=15` (`Wedge6_2Pt` degenerate pentahedron), `ELFORM=10` (`Tet4_1Pt`), and `ELFORM=13` (`Tet4_NodalPressure` material-scoped nodal volume/pressure averaging, cutting J2 cantilever locking shear by `61.6%` to within `0.38%` of LS-DYNA R12); native mixed VTK topology export (`VTK_HEXAHEDRON`, `VTK_WEDGE`, `VTK_TETRA`).
- **General 6-DOF Multi-Rigid Bodies, `CNRB` & Oblique Section Cuts (`src/common/rigid_body.hpp`, `src/common/rigid_setup.hpp`)**: Unified 6-DOF quaternion rigid-body dynamics with energy- and angular-momentum-conserving implicit-midpoint Euler spin integration (`< 1e-10` drift) for `*MAT_RIGID`, `*CONSTRAINED_RIGID_BODIES`, `*CONSTRAINED_EXTRA_NODES_{NODE,SET}`, `*CONSTRAINED_NODAL_RIGID_BODY[_SPC]`, `*BOUNDARY_PRESCRIBED_MOTION_RIGID` (with `BIRTH`/`DEATH` step clipping), and `*LOAD_RIGID_BODY`, plus `*LOAD_BODY_{X,Y,Z,PARTS}` and arbitrary-normal `*DATABASE_CROSS_SECTION_PLANE` cuts.
- **Structural Checkpoint v2 & Verification (`test_m5_frontend_multimat_rigid_tet`)**: Saves multi-IP histories (`solid_ip_state`) and 6-DOF rigid-body states with backward compatibility for v0.4.0 v1 checkpoints; verified bit-exact across `1..N` CPU threads, mid-run restarts, and CUDA GPU ([M5 verification notes](STRUCTURAL.md#m5-regression-cases)).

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
