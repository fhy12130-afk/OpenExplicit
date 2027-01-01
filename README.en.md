<div align="center">

# OpenExplicit

**Vendor-independent, zero-dependency open-source implicit and explicit finite element kernel**<br/>
**Run verified nonlinear structural simulations on whatever compute you have — whether a consumer GPU or any multi-core CPU**

[简体中文](README.md) · [Roadmap](ROADMAP.md) · [Structural Solver & Deck Spec](STRUCTURAL.md) · [Changelog](CHANGELOG.md) · [Contributing](CONTRIBUTING.md)

[![License: MIT](https://img.shields.io/badge/License-MIT-crimson.svg)](LICENSE)
![Version](https://img.shields.io/badge/Release-v3.0.0-0ea5e9)
![C++17](https://img.shields.io/badge/Standard-C%2B%2B17%20%7C%20CUDA%2017-2563eb)
![Zero Dependencies](https://img.shields.io/badge/Dependencies-Zero-059669)
![Backends](https://img.shields.io/badge/Backends-Multi--Thread%20CPU%20%7C%20CUDA%20%7C%20Metal-7c3aed)
[![CI](https://github.com/fhy12130-afk/OpenExplicit/actions/workflows/ci.yml/badge.svg)](https://github.com/fhy12130-afk/OpenExplicit/actions/workflows/ci.yml)

</div>

---

## From deck to results

OpenExplicit is a C++17 implicit and explicit finite element solver for impact, blast loads and residual capacity analysis. It reads [LS-DYNA, Abaqus and Gmsh inputs](STRUCTURAL.md). Multi-core CPU and CUDA GPU execution share [element, constitutive, coupling and contact code](src/common/). A CPU build needs only CMake and a C++17 compiler.

The distribution includes a [generator for 12 engineering cases](tools/gen_v1_validation_matrix.py). After the [quick start](#quick-start), compare the [measured results and tolerances](STRUCTURAL.md#m10-validation-matrix) or use `--check-deck` to inspect your own input.

## M23 · OpenExplicit Desktop v3.0 engineering workstation

[24 milestones from M0 through M23](ROADMAP.md) span the first CUDA smoke test to an integrated [Desktop workflow](desktop/README.md) for structural, impact, seismic and thermal analysis.

1. In **Template Studio**, choose a concrete column under blast or compression, cantilever or box girder, Taylor rod, lead-rubber bearing, fire-exposed column or Riks arch or softening column. Edit parameters and review the cards, mesh counts and supported backends. Beam and Riks templates write either `.k` or `.inp`.
2. **Generate & Add to Queue** saves an isolated deck and runs `--check-deck` and `--mesh-quality`. The default concrete column uses solids only, compatible with multi-core CPU, CUDA and Apple Silicon Metal v2 FP32. See [model assumptions and limits](STRUCTURAL.md#m23-engineering-workstation).
3. Under **Artifacts & preview**, slice along X, Y or Z and pick a surface or section to read its element ID and field value. Native WebGL2 uses no external 3D library and falls back to Canvas 2D. Physical frames stay at **true 1× deformation**. A manual color range displays the clamped limits and true extrema on screen and in **2× / 4× transparent PNGs**.

The [release matrix](https://github.com/fhy12130-afk/OpenExplicit/releases) targets Windows x64 (MSI), macOS arm64 (DMG) and Linux x64 (AppImage and DEB). Check each release for published files and checksums.

## M22 · Preload, seismic response and CUDA subcycling (v2.8.0)

The [rubber bearing](examples/m22_abaqus_multistep_contact.inp) undergoes static compression followed by an explicit platen pulse. Abaqus decks can also continue from static equilibrium into prestressed modes or Riks analysis. Single-step heat conduction and coupled thermal analysis use the M15 solvers. See the [supported cards and limits](STRUCTURAL.md#m22-preload-damping-and-frequency-response).

The [two-storey frame](examples/m22_seismic_frame_rsa.k) includes a design spectrum and Rayleigh damping. CPU FP64 gives 1.967263 and 5.150362 Hz. The [equivalent CSV spectrum](examples/m22_design_spectrum.csv) gives 94.081 kN SRSS and 94.128 kN CQC base shear. Node 30 has a 37.998 mm CQC envelope. VTU coordinates use physical displacement at 1×. Each FRF row reports the largest translational component at that frequency.

```sh
./build/openexplicit --check-deck examples/m22_abaqus_multistep_contact.inp --json
./build/openexplicit --deck examples/m22_abaqus_multistep_contact.inp --json bearing.json
./build/openexplicit --deck examples/m22_seismic_frame_rsa.k --response-spectrum examples/m22_design_spectrum.csv --spectrum-dir X --spectrum-out rsa.json --vtu roof.vtu
./build/openexplicit --deck examples/m22_seismic_frame_rsa.k --frf 0:10:101 --frf-method modal --frf-out frf.csv
./build/openexplicit --backend cuda --assembly gather --deck examples/m19_graded_subcycle.k --subcycle 8 --json graded.json
```

The last command requires CUDA hardware. The JSON `eval_savings_pct` measures avoided element evaluations. Measure wall time separately on the same device for both runs. Pair the ABI 3 CUDA plugin with the CLI from the same build.

## M21 · Measured R12 results and Metal GPU v2 (v2.6.0)

The [five double-precision R12 references](tests/data/r12_m13_m15_refs.json) come from two-rank ANSYS v221 MPP runs. The table shows one CPU FP64 regression metric per deck. See the [full acceptance table](STRUCTURAL.md#m21-r12-regression-and-metal-v2) for the other checks, limits and model differences.

| Deck | Metric | Measured R12 | OpenExplicit | Relative error |
|---|---|---:|---:|---:|
| [Taylor rod](examples/m13_taylor_jc.k) | Final length ratio | 0.670256 | 0.660162 | 1.506% |
| [Pile and soil](examples/m13_geotech_ssi.k) | Peak horizontal displacement (mm) | 5.16733 | 5.13502 | 0.625% |
| [Lead-rubber bearing](examples/m14_lrb_rubber.k) | Final internal energy (J) | 377.536 | 377.697 | 0.0427% |
| [CFRP impact](examples/m14_cfrp_impact.k) | Striker end velocity (m/s) | −143.342 | −145.180 | 1.282% |
| [Thermal bar](examples/m15_thermal_bar.k) | Node 9 axial expansion (mm) | 0.601401 | 0.601402 | 0.000232% |

Metal v2 runs explicit solid models on Apple Silicon. Separate tests compare its results with CPU FP32 on the same models.

| Capability | Metal v2 |
|---|---|
| Mixed solids | Hex8 (1/2), Tet4 (10/13 with nodal pressure projection for 13), Wedge6 (15) |
| Materials | Elastic, J2, K&C and CSCM with generated or direct parameters, rate effects, damage and erosion |
| Loads | ConWep, follower pressure, non-reflecting boundaries and superimposed nodal loads |
| Execution | Gather / Atomic, mass scaling, CPU ↔ Metal FP32 restart |
| Requires another backend | Beams, shells, contact, rigid bodies, implicit solves, multiphysics and subcycling |

```sh
./build/openexplicit --backend metal --deck examples/m21_cscm_conwep.k \
  --d3plot d3plot --binout binout0000 --vtu panel.vtu
OPENEXPLICIT_REQUIRE_METAL=1 ctest --test-dir build -R 'test_m(17|21)_' -V
```

## M20 · Playback, curve comparison and parameter sweeps

[Desktop 3.0](desktop/README.md) plays multi-volume `d3plot` histories at **true 1× deformation**, exposing live interior faces after erosion. Select `d3eigv` to animate a normalized mode. Only modes have a visual amplitude control. Manual color limits display the chosen range alongside the original full-field extrema.

**Curve Compare** overlays CSV or LS-DYNA ASCII histories by entity and column. Inspect peak error, RMSE, NRMSE, maximum absolute error and impulse error, then export CSV or SVG. **DOE sweep** generates up to 100 cases from one or two numeric parameters in the main deck, queues each for preflight and writes `doe_summary.csv` after all cases finish.

Build the CLI, then run `python -m pip install ./python` from the repository root for the [Python 3.9+ SDK](python/README.md). This example reads final coordinates and LSDA kinetic energy from an isolated impact run. See [field, time and metric conventions](STRUCTURAL.md#m20-post-processing-and-automation).

```python
import pyopenexplicit as oe

job = oe.run_deck("examples/m9_impact.k", "impact", backend="cpu", d3plot=True, binout=True)
plot = oe.D3Plot(job.out_dir / "d3plot")
print(plot.read_state(-1).coords[0])
print(oe.Binout(job.out_dir / "binout0000").read("glstat", "kinetic_energy")[-1])
```

## M19 · Arc length and multi-rate explicit stepping

[Static continuation](STRUCTURAL.md#proportional-static-continuation) follows a descending load branch through a limit point with NSOLVR 9 or 6 and Abaqus `*STATIC, RIKS`. For the shallow truss plot node 2's `-uy_m` against the downward load `0.006 × load_factor` N. The time column gives cumulative arc length.

```sh
./build/openexplicit --deck examples/m19_mises_truss_riks.k --sample-every 1 --db-dir truss --json truss.json
./build/openexplicit --deck examples/m19_mises_truss_riks.inp --pvd path.pvd --plot-every 5 --json path.json
./build/openexplicit --deck examples/m19_graded_subcycle.k --subcycle 8 --json bar.json
```

[Subcycling](STRUCTURAL.md#explicit-cpu-multi-rate-stepping) is opt-in for CPU or CUDA Gather solids. Choose a maximum ratio of 2, 4, 8 or 16. Inspect actual tier counts and evaluation savings in the `subcycling` JSON object. Output at every tick can eliminate the savings. [CUDA coupling](STRUCTURAL.md#explicit-cuda-coupling) keeps local thermal and undrained updates on device. Pair the CLI and CUDA plugin from the same build.

The [Case 09 audit](STRUCTURAL.md#m19-case-09-physical-audit) measures nine variants. Explicit SOFT=0 brought the force peak close to R12, leaving a 2.31 mm midspan deflection gap. The baseline model and solver defaults are unchanged.

## M18 · Abaqus, Gmsh and pre-solve mesh quality

The CLI and [Desktop](desktop/README.md) recognize `.k`, `.key`, `.dyn`, `.inp` and `.msh` case-insensitively. The [Abaqus subset](STRUCTURAL.md#m18-mesh-import-and-cfl-diagnostics) covers single steps, selected two-step analyses, assemblies and isotropic elastic or piecewise plastic materials. Preflight reports unsupported physics with source locations. Inspect raw Gmsh ASCII 2.2 or 4.1 meshes using reference steel. Supply a [JSON configuration](GMSH.md) to solve.

```sh
./build/openexplicit --check-deck examples/m18_abaqus_cantilever.inp --json
./build/openexplicit --deck examples/m18_abaqus_cantilever.inp --vtu static.vtu
./build/openexplicit --mesh-quality examples/m18_gmsh_beam_v4.msh --json --export-initial-vtu initial.vtu
./build/openexplicit --deck examples/m18_gmsh_beam_v4.msh --gmsh-config examples/m18_gmsh_beam_config.json --json beam.json
```

Select any of the ten shortest positive CFL steps in Desktop to highlight the element on the undeformed 1× mesh. Repair inverted or degenerate cells first. The negative `DT2MS` estimates for 1% and 5% added mass leave the input unchanged.

## M17 · Apple Silicon Metal

On macOS, the default build links the system Metal and Foundation frameworks and compiles embedded shaders at runtime. No separate GPU SDK is required. To try the 5,000-element elastic bar on an Apple GPU, run the following from the repository root.

```sh
cmake -S . -B build_metal -DCMAKE_BUILD_TYPE=Release
cmake --build build_metal --target openexplicit --parallel 4
./build_metal/openexplicit --detect-hardware --json
./build_metal/openexplicit --backend metal --prec fp32 --mesh s --tend 0.020 --vtu bar.vtu
./build_metal/openexplicit --backend metal --deck examples/m17_hex8.k --pvd beam.pvd
```

In [Desktop](desktop/README.md), choose **Apple GPU (Metal · FP32)**. The badge shows Metal’s recommended working set in shared RAM. Metal v2 supports the mixed solids and loads listed above. Use `--backend auto` to allow CPU fallback for unsupported models, including shells, beams, contact and implicit analysis. Explicit Metal requests reject FP64. In the M17 measurements on a 10-core **Apple M5** (`100,000` Hex8 × `500` steps, `FP32`, wall time including setup), Metal reaches **`6.47 ns/zone-cycle`** (**`5.14×`** vs 10-thread CPU `33.27 ns`) for Elastic Atomic and **`7.32 ns/zone-cycle`** (**`5.03×`**) for J2 Plasticity Atomic, with seamless Metal↔CPU FP32 checkpoint exchange. See [supported features, restart and live GPU tests](STRUCTURAL.md#m17-apple-silicon-metal).

## M16 · OpenExplicit Desktop and portable CLI

Choose a package on the [releases page](https://github.com/fhy12130-afk/OpenExplicit/releases). Windows x64 has an MSI and a portable ZIP. Linux x64 has an AppImage, DEB and CLI tarball. macOS arm64 has a DMG and CLI tarball. Check the assets against `SHA256SUMS.txt`.

[Desktop](desktop/README.md) runs the CLI as a child process. Switch from Chinese to English with **EN**. Drop a deck or folder, inspect blocking source lines, compare memory estimates with free capacity and run jobs in sequence. View live energy and timestep charts, send sense switches, inspect a true-scale VTU mesh, chain a dynain stage or run a self-contained deck over SSH. Importing private d3dump or d3full files requires a matching licensed LS-DYNA installation for a one-cycle restart.

```sh
cmake -S . -B build_portable -DCMAKE_BUILD_TYPE=Release -DOPENEXPLICIT_DYNAMIC_CUDA_PLUGIN=ON
cmake --build build_portable --config Release --target openexplicit --parallel 4
./build_portable/openexplicit --detect-hardware --json
./build_portable/openexplicit --check-deck examples/m9_impact.k --json
./build_portable/openexplicit --peek-lines examples/m9_impact.k:42:2
```

Dynamic CUDA loading defaults to OFF for development and is ON in release packaging. Keep the matching `openexplicit_cuda.dll` or `libopenexplicit_cuda.so` alongside the executable. With no usable GPU, the portable CLI handles `--backend gpu` on CPU using the specified thread count or all logical CPUs by default. See [inventory fields, memory weights and plugin compatibility](STRUCTURAL.md#m16-portable-backend-and-inspection).

## Architecture & Features (v3.0.0)

```mermaid
flowchart TD
    Studio["Template Studio · 6"] --> Deck
    Gen["12 validation decks<br/>tools/gen_v1_validation_matrix.py"] --> IO
    Deck[".k + dynain / .inp / .msh"] --> IO["Preflight and parsing<br/>src/io"]
    IO --> Core["Solids, shells, beams, cables, discrete and rigid bodies<br/>Materials, CBIS, contact and loads<br/>src/common"]
    Core --> CPU["C++17 ThreadPool<br/>FP64 / FP32"]
    Core --> GPU["CUDA 17<br/>FP64 / FP32"]
    Core --> Metal["Metal v2 · mixed solids<br/>FP32"]
    CPU --> Output["d3plot · LSDA · ASCII · VTU/PVD · CSV<br/>Dynamic restart · JSONL + controls"]
    GPU --> Output
    Metal --> Output
    Core --> Implicit["Newton · BFGS · Newmark · HHT<br/>LDLᵀ / PCG · Lanczos<br/>src/implicit"]
    Core <--> Scalars["T · Biot u–p<br/>src/multiphysics"]
    Scalars --> Implicit
    Implicit --> Output
    Implicit --> Eigen["eigout · CSV · d3eigv"]
    Output --> View["WebGL2 / Canvas 2D · XYZ · PNG"]
    Eigen --> View
    Output --> Check["R12 checks and same-precision backend comparisons<br/>test_m10_v1_validation"]
    Ref["SCNet R12.1-190"] --> Check
```

### M15 heat transfer, thermal stress and saturated soil

The [fire column](examples/m15_fire_column.k) heats a steel section by convection and radiation, then compresses it by 10 mm and partially unloads it. In the CPU FP64 regression the force at 10 mm falls from 3.63 MN at ambient temperature to 1.23 MN after heating. The first frequency after unloading falls from 105.05 to 44.74 Hz. The [soil column](examples/m15_terzaghi_consolidation.k) drains through its top under a 100 kPa step load. Settlement approaches 20 mm.

Use `SOLN=1` for heat transfer alone and `SOLN=2` for thermal strain, material softening and plastic heating. Pore fluid can be activated independently. See [card layouts, units, verification and scope](STRUCTURAL.md#m15-solid-multiphysics). The commands below write `thout.csv`, `thout`, nodal temperature in d3plot, `poreout.csv` and a VTU time series with excess pressure.

```sh
./build/openexplicit --check-deck examples/m15_fire_column.k
./build/openexplicit --deck examples/m15_fire_column.k --db-dir out/fire --db-dt 10 \
  --lsdyna-ascii-dir out/fire --d3plot out/fire/d3plot --post-modal 2 --eigout out/fire/eigout --d3eigv out/fire/d3eigv
./build/openexplicit --deck examples/m15_terzaghi_consolidation.k --db-dir out/soil --db-dt 1 --pvd out/soil/soil.pvd
ctest --test-dir build -R test_m15_multiphysics --output-on-failure
```

### M14 cyclic bearing and laminate impact

The [bearing example](examples/m14_lrb_rubber.k) combines Mooney–Rivlin and Ogden rubber layers, a guided steel shim and a yielding lead plug. A prescribed axial shortening is held during cyclic shear. The [impact example](examples/m14_cfrp_impact.k) drives a guided rigid striker at 150 m/s into a clamped cross-ply CFRP plate and tracks matrix and fiber failure by ply.

Rubber also works in shells. Solids support crushable foam, low-density foam and brittle cracking. Composite shells accept thickness, angle and material for 1–16 plies. See the [card layouts, history fields and validation limits](STRUCTURAL.md#m14-finite-strain-and-layered-shells).

```sh
./build/openexplicit --check-deck examples/m14_lrb_rubber.k
./build/openexplicit --deck examples/m14_lrb_rubber.k --vtu bearing.vtu --json bearing.json
./build/openexplicit --deck examples/m14_cfrp_impact.k --d3plot impact/d3plot --vtu impact.vtu
ctest --test-dir build -R test_m14_hyper_foam_composite --output-on-failure
```

### M13 impact and soil–structure interaction

Johnson–Cook (`*MAT_015`) supports rate-dependent hardening, adiabatic heating, fracture and spall in solids, shells and beams. For solids, field 4 of `*PART` selects a linear polynomial, Grüneisen or tabulated compaction EOS. Four 3D soil laws cover Soil and Foam, Mohr–Coulomb, Drucker–Prager and Geologic Cap (`*MAT_005/173/193/025`). Legacy models without an independent EOS allocate no extended history or offset arrays.

```sh
./build/openexplicit --check-deck examples/m13_taylor_jc.k
./build/openexplicit --deck examples/m13_taylor_jc.k --threads 2 --json rod.json --vtu rod.vtu
./build/openexplicit --deck examples/m13_geotech_ssi.k --threads 2 --json pile.json --vtu pile.vtu
ctest --test-dir build -R test_m13_eos_jc_geotech --output-on-failure
```

On CPU FP64 the 190 m/s copper rod shortened to 66.0% of its initial length. The foot radius grew by a factor of 1.61 and the peak temperature rise was 103.7 K. The pile example applies four implicit gravity increments before an explicit lateral pressure pulse. See the [card and history layouts](STRUCTURAL.md#m13-materials-and-equations-of-state) and [verification results and scope](STRUCTURAL.md#m13-verification).

### M12 implicit analysis and phase transfer

Run three analyses on the same cantilever mesh. The last command switches from static preload to explicit free vibration at 10 ms, then extracts two modes in memory. Compare `intact_frequencies_hz` and `damaged_frequencies_hz` in the JSON report.

```sh
./build/openexplicit --deck examples/m12_static.k --implicit-solver pcg --db-dir out/static --db-dt 0.25
./build/openexplicit --deck examples/m12_modal.k --eigout out/eigout --d3eigv out/d3eigv
./build/openexplicit --deck examples/m12_switch.k --post-modal 2 --eigout out/post/eigout \
  --d3eigv out/post/d3eigv --json out/post.json
```

The [six control cards](STRUCTURAL.md#implicit-cards) share the `*CONTROL_IMPLICIT_` prefix. Use `GENERAL` for phase selection, `AUTO` for step control, `SOLUTION` for Newton or BFGS, `DYNAMICS` for Newmark or HHT, `EIGENVALUE` for modes and `BUCKLE` for linear buckling. Use `IMFLAG=-LCID` to select a curve or `IMFLAG=2` for curve 2. Values above 0.5 select implicit integration.

A static preload hands off zero velocity. A dynamic phase retains velocity. Both transfer displacement, stress and material history. Checkpoint v6 reads v5. Assembly, sparse LDLᵀ and eigenanalysis run on the CPU. CUDA accelerates PCG sparse products and reductions. Binary modes store normalized shapes at 1× with frequency or load factor as the time field. See [methods and limitations](STRUCTURAL.md#m12-implicit-analysis-and-phase-transfer) and [R12 comparisons](STRUCTURAL.md#m12-verification).

### M11 native output and live control

Run the [mixed impact](examples/m9_impact.k), then read the exported state into a new stage.

```sh
./build/openexplicit --deck examples/m9_impact.k --steps 150 \
  --d3plot out/d3plot --binout out/binout0000 --lsdyna-ascii-dir out \
  --save-restart-deck out/stage --ipc-jsonl out/status.jsonl --control-file out/control
./build/openexplicit --deck out/stage/continue_in_lsdyna.k --steps 5
```

Use a fresh output directory. The stage starts at time zero with the original curves. Use a binary checkpoint to retain the solver clock. The [format and control guide](STRUCTURAL.md#m11-native-output-and-dynamic-restart) lists supported fields, switch defaults and the scope of R12 fixture testing. The [impact audit](STRUCTURAL.md#m11-impact-audit) explains why Case 12 has no force on newly exposed faces and which Case 09 discrepancies remain unresolved.

### VTU, PVD and CSV

M9 exports the [mixed impact example](examples/m9_impact.k) as nine frames, eight history tables, a final grid and a `dynain` file for the next loading stage.

```sh
./build/openexplicit --deck examples/m9_impact.k --pvd impact.pvd --vtu final.vtu --db-dir history --save-dynain stage1.dynain
```

Open `impact.pvd` in ParaView and press Play. Points already contain **1×** physical coordinates `X0 + u`. Applying Warp By Vector again doubles the displacement. Deck intervals apply by default. Override them with `--plot-dt` or `--plot-every` and `--db-dt`. Include `stage1.dynain` alongside the topology, materials, sections and new loading conditions for the next stage. See [sampling, table fields and springback](STRUCTURAL.md#m9-output-and-springback).

M8 adds 3D spatial hashing for multiple contact interfaces, rigid impacts, self-contact, eroding surfaces and tied meshes. Try the [oblique hammer](examples/m8_oblique_drop.k) and see [contact output, limitations and R12 comparisons](STRUCTURAL.md#m8-general-3d-contact).

M7 adds quadrilateral and triangular shells, general beam sections, trusses, prestressed cables, discrete springs, dampers and point masses. Try the [mixed model](examples/m7_mixed.k) or the [oscillator](examples/m7_sdof.k). The [verification notes](STRUCTURAL.md#m7-verification) cover load-curve sensitivity and the open 25 ms R12 displacement discrepancy.

M6 adds rate-sensitive steel and concrete, MAT_159 CSCM, ConWep pulses, pressure loads, initial velocities, multi-criterion erosion and absorbing boundaries. Start with the [reinforced concrete panel](examples/m6_rc_panel.k) and review the [unit conventions and R12 comparisons](STRUCTURAL.md#m6-dynamic-materials-and-loads).

- **CPU and CUDA** share the core physics code. The C++17 worker pool (`--threads N|auto`) uses a fixed Gather order across thread counts and lock-free atomic CAS for Atomic assembly. Mechanical-only explicit cycles stay resident on CUDA. Coupled cycles synchronize at scalar solves and can use CUDA SpMV for PCG.
- **Apple Metal** uses unified memory for nodal fields and element histories. Explicit solid models support Gather and Atomic assembly and FP32 checkpoint exchange with CPU.
- **Large-Coordinate `FP32` Shift Invariance (`X0 + u` Split)**: Separates reference coordinates `X0` from displacements `u` while keeping the step clock and prescribed motion in `FP64`, preventing sub-micron quasi-static increments from being swallowed by `FP32` ULP rounding at meter-scale coordinates (`y = 3.0 m`).
- **K&C Release III Concrete (`--material kc`), Compaction EOS, Erosion & `dynain` Bridge**: Three-surface (`yield / maximum / residual`) pressure-dependent concrete damage (`40.43 MPa` baseline + auto-scaling for arbitrary `A0 < 0`), Willam-Warnke Lode-angle section, non-associative dilation, crack-band fracture-energy regularization (`wc`), 10-point tabulated compaction EOS, volumetric/principal-strain erosion (`*MAT_ADD_EROSION`), and 15-slot `*INITIAL_STRESS_SOLID` (`NHISV=8, IVEFLG=1`) ASCII import/export.
- **6-DOF Hughes-Liu Rebar Cage, `CBIS` Coupling & `RZ` Rigid-Plate Frictional Contact**: Corotational 4-fiber circular Hughes-Liu beams (`*INITIAL_STRESS_BEAM` 60-field import and export), immersed Beam-in-Solid (`CBIS`) momentum projection with automatic permanent unbinding upon concrete erosion, 2D-bucketed two-way `SOFT=1` Coulomb frictional contact with `RZ` eccentric plate tilt, global mass damping, physical gravity, selective mass scaling (`DT2MS`), and cross-section force planes.
- **Streaming `.k` / `dynain` Reader & True `1×`-Scale VTK Writer**: Parses free comma format and touching fixed-width columns (`10I8`, `I8+3F16`, `8F10`, `5F16`) in a single pass, and writes deformed `VTK_HEXAHEDRON` + `VTK_LINE` meshes at exact physical coordinates `X0 + 1.0 * u` (never magnifying displacements).

---

## M10 cross-domain blind validation of 12 cases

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

The supplied validation notes give the case 07 rebar reference and approximate 11 translations at 40 ms. Both CPU and CUDA in both precisions give 41.25 and 43.02 mm for nodes 1 and 17 (reference ≈41 and ≈43 mm). The JSON field `ux_end_mm=0` for 11 comes from the rotation table and is excluded. For 12 the R12 starting entry is a peak. OpenExplicit's initial and peak energies both equal 2119.5 J. All 15/15 CTest targets (including all 48 CPU/CUDA `FP64+FP32` trajectories in `test_m10_v1_validation`, `118.88 s`) pass on the RTX 4080.

**Limits of the comparison.** In 09 the hammer rebounds on both CPU and CUDA with 10-digit identical primary impact force (`526.277 kN`), while midspan deflection magnitude is about 27% below R12 and late-time CSCM fracture chatter spreads the small residual rebound velocity across math libraries (`+0.99`–`+1.50 m/s`, total velocity reversal `Δv = 6.99–7.50 m/s`). In 10 thin-walled buckling bifurcation separates final internal energy across host/device and precision (`5267.0 J` macOS FP64, `4703.7 J` Windows FP64, `4726.5 J` CUDA FP64, `4581.4 J` FP32). In 12 all backends delete eight cells and expose 20 interior faces; no force on a newly exposed face was recorded, so the energy drop cannot be attributed to renewed contact with the inner layer.

Case 01 removes 92.36% of mechanical energy vs 96.09% in R12. The relative free-spin KE range in 04 is 5.43 × 10⁻¹⁵. All four tendons in 08 gain over 15 kN from 50 kN. Case 10 reimports the deformed nodes and 768 shell stress records.

### Reproduce the measurements

With Python 3, CMake generates `build/v1_matrix` during the build. The generator also runs separately. Without Python the M10 test runs only the C++ case 04 rigid-body subset. With CUDA and an available device the test also checks both precisions against R12 and the matching CPU run. See [measurement definitions, tolerances and validation limits](STRUCTURAL.md#m10-validation-matrix).

```sh
python3 tools/gen_v1_validation_matrix.py --out-dir decks
./build/openexplicit --check-deck decks/case10_steel_tube_crush_dynain.k
./build/openexplicit --deck decks/case10_steel_tube_crush_dynain.k --threads 4 --backend cpu --prec fp64 --db-dir tube_db --save-dynain tube.dynain
ctest --test-dir build -C Release -R test_m10_v1_validation -V
```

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
| **M3b CBIS Composite Axial Stiffness** (target `400.85 MN/m`) | — | **`399.86 – 402.66 MN/m`** | **`≤ 0.46%`** |

### 2. M3d residual capacity of damaged RC columns

The following table preserves the original M3d CPU, GPU and R12 measurements. Version 1.0.0 corrects CBIS damping of compatible motion. The [updated CPU runs](STRUCTURAL.md#m3d-residual-capacity) give 830.68 kN for the crater without database step alignment, compared with 830.80 kN in 07 with alignment. The R12 reference for 07 comes from the separate SCNet series.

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

Local v1.0.0 measurements used AppleClang 21 on macOS arm64, Release and four CPU threads. The final CTest run took **19.11 s** for all 24 trajectories across both precisions. A separate 40,000-element K&C Hex8 bar ran 500 FP64 Gather steps three times. The median loop time was **2.145 s** or **107.26 ns/element-step**, with a range of 2.088–2.624 s.

```sh
./build/openexplicit --mesh custom --nx 20 --ny 100 --nz 20 --material kc --steps 500 --prec fp64 --assembly gather --backend cpu --threads 4
```

The RTX 4080 and Apple M5 measurements below come from earlier releases. The pier entry covers the 2,000 steps actually run.

| Model & Physics | Elements | Backend & Mode | Steps | Loop Time | `ns / elem-cycle` | **Solver VRAM** | Notes |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: | :--- |
| **`Mesh-L` Linear Elastic** | `625,000` Hex8 | CUDA `FP32 Atomic` | `23,305` | `7.73 s` (`8.10 s` wall) | **`0.530`** (`1.89 Gz/s`) | **`135.0 MB`** | **`252×`** faster step rate vs 6-core R12 |
| **`Mesh-L` Mixed J2 Plastic** | `625,000` Hex8 | CUDA `FP32 Atomic` | `23,317` | `9.30 s` (`9.59 s` wall) | **`0.638`** (`1.57 Gz/s`) | **`152.5 MB`** | Full 20 ms trajectory `< 10 s` |
| **`Mesh-L` K&C Concrete** | `625,000` Hex8 | CUDA `FP32 Atomic` | `2k` / `12k` | `3.78 s` / `54.34 s` | **`3.03`** / **`7.25`** | **`153.1 MB`** | Exact `FP64` 3-surface + EOS return |
| **Production Blast-Damaged Pier (`MirrorFull`, `589 MB` `.k`+`dynain`)** | **`1,195,448`**<br/>(`1.178M` K&C + `17.8k` beams) | **CUDA `FP32 Atomic`** | `2,000` | `20.16 s` | `8.431` | `835.8 MB` | Additional parse time 13.05 s |
| **40k K&C Concrete on Laptop CPU** | `40,000` Hex8 | Apple M5 CPU `FP64 Gather` (`1→8` threads) | `500` | `4.65 s → 1.05 s` | `232.6 →` **`52.65`** | `0` (Host RAM) | **`4.42×`** CPU scaling, **`0.0` bit-exact** |

---

## Quick Start

### Build & Run Verification Suite (CPU-Only — Linux / macOS / Windows)

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DOPENEXPLICIT_ENABLE_CUDA=OFF -DOPENEXPLICIT_ENABLE_METAL=OFF
cmake --build build --config Release --parallel 4
ctest --test-dir build -C Release --output-on-failure -V
```

### Build & Run with CUDA GPU Acceleration

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DOPENEXPLICIT_ENABLE_CUDA=ON
cmake --build build --config Release --parallel 4
ctest --test-dir build -C Release --output-on-failure -V
```

On Windows, simply run `check.cmd` from the repository root (auto-detects Visual Studio Build Tools and CUDA, or falls back to CPU-only when CUDA is absent).

### Command-line reference

| Option | Effect |
|---|---|
| `--detect-hardware [--json]` | Inspect the CPU, RAM, NVIDIA driver, plugin, CUDA and Metal devices. |
| `--peek-lines FILE:LINE[:RADIUS]` | Read a 1-based source line with context as JSON. The default radius is 3. |
| `--check-deck FILE` | Inspect the deck without solving. Use `--json` for stdout or `--json PATH` for a file. Exit 2 reports unsupported cards or formulations, exit 1 an input or option error. Review ignored cards even after exit 0. |
| `--deck FILE` | Assemble and solve an LS-DYNA, Abaqus or configured Gmsh model. |
| `--mesh-quality FILE` | Inspect without solving. Accepts `--json [PATH]` and `--export-initial-vtu OUT.vtu`. |
| `--gmsh-config [FILE.json]` | With no path the flag selects the adjacent `<stem>.oe.json`. Omit the flag to inspect the raw mesh. |
| `--backend cpu\|gpu\|cuda\|metal\|auto` | CPU is the default. `gpu` prefers CUDA and then Metal. `auto` allows CPU fallback. |
| `--implicit-solver auto\|ldl\|pcg` | Choose the implicit equilibrium solver. The default is `auto`. |
| `--eigout PATH` | Write the eigenvalue and participation tables plus CSV. Defaults to `eigout`. |
| `--d3eigv PATH` | Write the binary mode family. Defaults to `d3eigv`. |
| `--post-modal N` | Compare N reference and final frequencies after time integration. |
| `--threads auto` or `--threads N` | Use hardware concurrency or set the CPU worker count. The default is one. |
| `--prec fp64\|fp32`, `--assembly gather\|atomic` | CPU and CUDA default to FP64. Metal requires FP32. Deterministic Gather is the default. |
| `--d3plot PATH` | Write geometry and numbered volumes at true scale. `--d3plot-prec sp\|dp` defaults to SP. `--d3plot-max-mb N` defaults to 1024 MiB. |
| `--binout PATH`, `--lsdyna-ascii-dir DIR` | Write LSDA and/or eight ASCII histories plus `d3hsp`. Thermal runs add ASCII `thout`. Both use the CSV database intervals. |
| `--save-restart-deck DIR` | With `--deck`, export the dynamic state and the new stage's input files. |
| `--ipc-jsonl PATH`, `--control-file PATH` | Stream events (`-` for stderr) and accept `pause`, `resume`, `sw1`, `sw2`, `sw3` and `stop`. |
| `--vtu FILE.vtu`, `--pvd FILE.pvd` | Write the final grid and/or a time series. Use `--plot-dt S` or `--plot-every N` to override the deck interval. |
| `--db-dir DIR` | Write eight structural tables and active thermal or pore histories. `--db-dt S` sets a common sampling interval. |
| `--save-dynain FILE` | Export deformed coordinates and material state for a new stage. Include the file with topology and new loads at time zero. |
| `--save-ckpt FILE`, `--load-ckpt FILE` | Save or resume a binary state with the same model and precision, including the step clock and contact history. |

### Example CLI Workflows

```bash
# Built-in cratered RC column pushdown using all CPU cores + true 1x-scale VTK export
./build/openexplicit --rc-column crater --threads auto --vtk crater_1x.vtk --csv crater.csv --json crater.json

# The RC column contains beams and contact. Use CUDA or multi-core CPU.
python3 tools/gen_m3d_rc_column_deck.py --preset pre_damaged --out rc_predamaged.k
./build/openexplicit --check-deck rc_predamaged.k --json compatibility.json
./build/openexplicit --deck rc_predamaged.k --backend auto --prec fp32 --assembly atomic --vtk predamaged_1x.vtk

# Stream a million-element engineering .k + dynain deck onto CUDA with binary checkpointing
./build/openexplicit --deck main.k --backend cuda --prec fp32 --assembly atomic --steps 50000 --save-ckpt pier_50k.bin
./build/openexplicit --deck main.k --backend cuda --prec fp32 --assembly atomic --load-ckpt pier_50k.bin --vtk pier_final.vtk
```

---

## Roadmap

See [ROADMAP.md](ROADMAP.md) for details:
- [x] **M0** checks the CUDA build and device with a [smoke test](check.cu).
- [x] **M1**: Updated-Lagrangian Hex8, exact-volume FB stiffness hourglass, `X0 + u` FP32 shift invariance, `CPU / CUDA` × `Gather / Atomic` parity.
- [x] **M2**: Mixed-hardening J2 elastoplasticity, objective Jaumann integration, bit-exact binary checkpoint/restart.
- [x] **M3**: K&C three-surface concrete damage + tabulated compaction EOS + erosion + 15-slot `dynain`, 6-DOF 4-IP Hughes-Liu rebar beams + `CBIS` coupling, `RZ` rigid-plate frictional contact, R12-verified RC column presets, and `1.20M`-element production bridge-pier GPU validation.
- [x] **M4**: Zero-dependency `C++17` multi-threaded CPU pool (`0.0` bit-exact `Gather` across thread counts), single-pass streaming `.k` / `dynain` unstructured reader, and strict `1×` true-deformation-scale `.vtk` exporter.
- [x] **M5** adds [deck checks](STRUCTURAL.md#m5-input-and-compatibility), per-part materials, mixed Hex8 / Wedge6 / Tet4, selective loads, section planes and six-DOF rigid bodies.
- [x] **M6–M8** add rate-dependent materials, blast loads, shells, beam and cable sections, discrete elements and 3D contact.
- [x] **M9** adds binary VTU/PVD output, eight CSV databases and two-way `dynain` transfer for solids, beams and shells.
- [x] **M10 / v1.0.0** adds 12 cross-domain R12 cases, a keyword reference and CPU / CUDA regression checks.
- [x] **M11 / v1.1.0** adds native LS-DYNA databases, a dynamic stage package, live controls and the Case 09/12 audit.
- [x] **M12 / v1.3.0** adds implicit statics and dynamics, modal and buckling analysis, in-memory phase transfer and post-impact frequencies.
- [x] **M13 / v1.5.0** adds Johnson–Cook, three independent equations of state, four soil models and optional history storage.
- [x] **M14 / v1.7.0** adds finite-strain rubber, two foams, layered composite shells and brittle damage.
- [x] **M15 / v1.9.0** adds thermal and Biot coupling for solids, with scalar histories and restart.
- [x] **M16 / v2.0.0** adds the optional CUDA plugin, desktop workbench, hardware inventory, memory estimates and three-platform release workflow.
- [x] **M17 / v2.1.0** adds [Apple Silicon Metal](STRUCTURAL.md#m17-apple-silicon-metal) for FP32 explicit Hex8 simulations and the Desktop Apple GPU picker.
- [x] **M18 / v2.2.0** adds [Abaqus and Gmsh readers and CFL diagnostics](STRUCTURAL.md#m18-mesh-import-and-cfl-diagnostics).
- [x] **M19 / v2.3.0** adds [arc length and multi-rate subcycling](STRUCTURAL.md#m19-arc-length-and-subcycling).
- [x] **M20 / v2.5.0** adds [playback, curve comparison, DOE and the Python SDK](STRUCTURAL.md#m20-post-processing-and-automation).
- [x] **M21 / v2.6.0** adds [five R12 regressions and Metal mixed solids, CSCM and surface loads](STRUCTURAL.md#m21-r12-regression-and-metal-v2).
- [x] **M22 / v2.8.0** adds [Abaqus preload, Rayleigh damping, SRSS/CQC, FRF and CUDA subcycling](STRUCTURAL.md#m22-preload-damping-and-frequency-response).
- [x] **M23 / v3.0.0** adds [WebGL2, XYZ sections, transparent PNGs and six parametric templates](STRUCTURAL.md#m23-engineering-workstation).

---

## License

Released under the **[MIT License](LICENSE)**. Contributions are welcome — please see [CONTRIBUTING.md](CONTRIBUTING.md).
