# OpenExplicit structural solver

The C++17 library entry points are [solve_structural_cpu](src/cpu/structural_cpu.hpp) and [solve_structural_gpu](src/gpu/structural_gpu.hpp). Both accept [StructuralModel<T>](src/common/structural_model.hpp) with `T = float` or `double`. Link `fhy_cpu` or `fhy_gpu` as appropriate. The CLI uses this solver for `--rc-column` and `--deck`.

## M9 output and springback

Run the [mixed impact example](examples/m9_impact.k) from the repository root. A rigid hammer strikes a structure containing Hex8, Tet4, a quadrilateral shell, a beam, a cable and a spring.

```sh
./build/openexplicit --deck examples/m9_impact.k --threads 4 \
  --pvd impact.pvd --vtu final.vtu --db-dir history --save-dynain stage1.dynain
ctest --test-dir build -R test_m9_vtu_databases_dynain -V
```

Open `impact.pvd` in ParaView and press Play. Keep the sibling `impact_frames/` directory with the index. The deck requests a frame every 2.5 µs and a sample every 2 µs through 20 µs. Expect nine frames starting at `frame_00000.vtu`, eleven sample times and a `final.vtu` identical to the last frame.

### Coordinates and fields

The [writer](src/io/vtu_writer.hpp) uses VTK XML UnstructuredGrid 1.0 with raw appended data, little-endian UInt64 byte counts and offsets measured from the first byte after the underscore. `FieldData/deformation_scale` is always 1.0. Points use Float64 world coordinates **X0 + u** even for a Float32 solve. Applying Warp By Vector with the displacement field again would double the deformation. Use a VTK reader for the binary grid and a regular XML reader for the collection.

* Point arrays are `displacement` in m and `velocity` in m/s. These vectors and the floating-point cell fields use the solver precision.
* Cell arrays include external `part_id`, `element_id`, `element_kind`, `alive`, `pressure_pa`, `von_mises_pa`, `damage_or_epsp` and `axial_force_n`. Filter on `alive = 1` to hide deleted cells. Connectivity is retained across erosion.
* Kind 1 covers solids (VTK 12, 13, 10), 2 shells (9, 5), 3 beams and trusses (3), 4 cables (3), 5 discrete lines and point masses (3, 1), and 6 rigid meshes and standalone rigid points. Shared physical nodes appear once. A rigid vertex without an element uses its node ID.

### Sampling

| Requested output | Interval selection, highest priority first |
|---|---|
| `--vtu FILE` | Final state only |
| `--pvd FILE` | `--plot-dt S` or `--plot-every N`, then `*DATABASE_BINARY_D3PLOT` DT, then the solver sample cadence or 100 cycles |
| `--db-dir DIR` | `--db-dt S`, explicit `--sample-every N`, each table's `*DATABASE_...` DT, then the solver sample cadence or 100 cycles |

Intervals use seconds. A cold run includes step zero and always writes the final state once. An explicit `--sample-every 0` disables intermediate database samples unless `--db-dt` is set. Each PVD entry records the actual solver time. Runs controlled by end time can shorten a step at an output boundary, which may change the integration grid. Runs with `--steps` preserve their cycle grid and sample the first step crossing a requested time. Several crossings in one step yield one state. Use a cycle interval if the solver grid must remain unchanged.

On checkpoint resume the new series starts at the saved time. The new CSV files start at the next due sample. Time intervals stay aligned to multiples of DT from zero. Output-only work integrals for beams, shells, discrete elements, contacts and external loads restart with each run. Compare energy changes within one run. Choose distinct destinations for the next stage.

For library use, construct `fhy::StructuralWriter<T>` with the model and `fhy::OutputOptions`, then pass it to `solve_structural_cpu_stream<T>` or `solve_structural_gpu_stream<T>`. Call `close()` to check for late write errors. The [bar adapter](src/io/output_writer.hpp) uses `BarWriter<T>`. CUDA steps between output events keep the model on device. The host receives the batch clock and any compact legacy samples. An independent CSV event can transfer the arrays needed for those tables between plot frames. The final result includes the complete state.

### Split history databases

`--db-dir` creates all eight CSV files with headers, SI units, `step` and `time_s`. A table without matching objects has only its header. The names and selections follow the LS-DYNA databases. The [CSV schemas](src/io/database_writer.hpp) use one row per object and sample.

| File | Contents and conventions |
|---|---|
| `glstat.csv` | Step duration, energies, external work, total energy, ratio and added mass. Total = kinetic + internal + hourglass + spring/damper + contact sliding. The ratio divides total by initial energy plus external work. Signed contact work includes normal penalty storage, damping and friction and can decrease during separation. |
| `matsum.csv` | Part energy, momentum and eroded count. Shared-node inertia is apportioned by element mass. Compare part sums at matching times. |
| `spcforc.csv` | Support force and moment about the world origin. Set 0 counts each constrained degree of freedom once, including overlapping sets. |
| `rcforc.csv` | Equal and opposite slave and master force vectors per interface, with normal and tangential magnitudes. |
| `rbdout.csv` | Rigid center displacement and velocity, integrated rotation, spin, force and moment. |
| `nodout.csv` | Displacement and velocity for the union of `*DATABASE_HISTORY_NODE` and `*DATABASE_HISTORY_NODE_SET`, falling back to probes. |
| `secforc.csv` | Section force and compression-positive normal, concrete and rebar contributions. Coincident legacy Y cuts share the first section ID. |
| `elout.csv` | External EID, domain, stress components, plastic strain or damage and axial force for `*DATABASE_HISTORY_SOLID`, `_BEAM` and `_SHELL` selections. Beam stresses are area averages and shell stresses are thickness averages in local axes. |

### Starting a new loading stage

`--save-dynain PATH` writes an ASCII keyword file from the final state. A structural deck with `*INTERFACE_SPRINGBACK_LSDYNA` defaults to `dynain` in the working directory. An explicit destination takes precedence. The card triggers whole-model export. Part-set filtering is unavailable.

The receiving deck supplies the topology, parts, sections, materials, constraints and next load history. Keep the same external NIDs and EIDs. For example, a second stage with the original definitions separated into `model.k` and the new loading in `reload.k` can use

```text
*KEYWORD
*INCLUDE
model.k
*INCLUDE
stage1.dynain
*INCLUDE
reload.k
*END
```

The file supplies `*NODE` coordinates in I8 + 3E16.8 format. In OpenExplicit, a generated dynain can override the original coordinates by ID. For exchange with another reader, supply topology without duplicate node definitions. Deleted elements appear under `*DELETE_ELEMENT_SOLID`, `_BEAM` or `_SHELL` and have no initial stress record.

* `*INITIAL_STRESS_SOLID` stores one point for reduced Hex8 and Tet4, two for Wedge6 and eight for fully integrated Hex8. The material history counts are 0 for elastic, 5 for J2 and MAT_024 backstress, 8 for K&C and 28 for CSCM.
* `*INITIAL_STRESS_BEAM` stores fiber stresses, plastic strain, backstress and end axes (60 values for four Hughes–Liu fibers), axial stress for trusses or axial force for cables.
* `*INITIAL_STRESS_SHELL` uses one plane, the layer count, history count, NTENSR and LARGE. Each layer carries its natural thickness coordinate, global stress, plastic strain and optional backstress. The reader rotates to the receiving frame and interpolates between supplied layers when needed.

OpenExplicit comments preserve coordinate rounding residuals, stabilization state and discrete history. Other readers can ignore comments. Material history layouts, especially CSCM, need verification against the receiving solver. The M9 tests exercise OpenExplicit-to-OpenExplicit transfer. External LS-DYNA R12 loading has not been verified. The stage starts at time zero. Use `--save-ckpt` and `--load-ckpt` to resume the clock, velocities and contact history. `--load-dynain` is the separate K&C bar history overlay.

### M9 verification

The [M9 test](tests/test_m9_vtu_databases_dynain.cpp) checks all binary offsets and byte counts, topology and per-point coordinates at each frame (absolute tolerances of 1e−12 m for FP64 and 1e−6 m for FP32). The [history checks](tests/m9_database.hpp) reconcile global and part energies, reactions, contact forces and selected object histories with solver state. In the AppleClang CPU FP64 impact run the maximum sampled energy imbalance was about 0.0022%.

The [staged test](tests/m9_dynain.hpp) preloads constrained specimens, unloads partially and holds them at rest before writing the include. It compares each specimen's assembled forces and moments at the first evaluation of stage two and checks the retained yield threshold and concrete damage during reloading. The maximum relative jump in the CPU FP64 run was 3.0e−10 against a 0.002 threshold. CUDA builds also run the mixed case and compare stage histories and forces with CPU at 1e−5 tolerance.

The [CI workflow](.github/workflows/ci.yml) builds the CPU tests on Linux, macOS and Windows. A separate NVCC compile job links the GPU test branch without running it. Use a CUDA-enabled machine for the device checks. To reproduce the sanitizer runs with AppleClang, use separate build directories and allow extra time for the larger restart tests.

```sh
for san in address,undefined thread
do
  cmake -S . -B "build/$san" -DCMAKE_BUILD_TYPE=Release -DOPENEXPLICIT_ENABLE_CUDA=OFF \
    -DOPENEXPLICIT_TEST_TIMEOUT=1500 \
    -DCMAKE_CXX_FLAGS_RELEASE="-O2 -gline-tables-only -DNDEBUG -fno-omit-frame-pointer -fsanitize=$san -fno-sanitize-recover=all"
  cmake --build "build/$san" --parallel 4
  TSAN_OPTIONS=halt_on_error=1 ctest --test-dir "build/$san" --parallel 4 --output-on-failure
done
```

## M8 general 3D contact

Run the [oblique hammer](examples/m8_oblique_drop.k) to exercise an off-center rigid impact. The hammer starts 40 µm above the block and moves at (1, 0, −10) m/s. The contact force produces both translation and rotation. The deck requests `*INTERFACE_SPRINGBACK_LSDYNA`. Since M9 it writes a [springback file](#starting-a-new-loading-stage) at the end of the run.

```sh
./build/openexplicit --check-deck examples/m8_oblique_drop.k
./build/openexplicit --deck examples/m8_oblique_drop.k --threads 4 --sample-every 1 --csv contact.csv --json drop.json
ctest --test-dir build -R test_m8_contact_3d -V
```

### Interface selection

The reader consumes an optional `_ID` or `_TITLE` heading, then the selection, friction and penalty cards. General interfaces appear in deck order in `StructuralModel::contacts`. Each side can use segment sets (0), shell element sets (1), part sets (2), part IDs (3) or all parts (5). A node-set slave uses type 4. Solid segments should face outward. Shell contact is two-sided. Beam, truss and cable nodes participate as node slaves.

| Keyword after `*CONTACT_` | Search |
|---|---|
| `AUTOMATIC_SURFACE_TO_SURFACE`, `SURFACE_TO_SURFACE` | Automatic uses both directions at half weight. The plain form uses the specified slave side. |
| `AUTOMATIC_NODES_TO_SURFACE`, `NODES_TO_SURFACE` | Slave nodes against master facets, with full master reaction |
| `AUTOMATIC_SINGLE_SURFACE` | Exterior nodes against non-neighbor facets of the selected surface. SSID 0 selects all parts. |
| `ERODING_SURFACE_TO_SURFACE`, `ERODING_NODES_TO_SURFACE`, `ERODING_SINGLE_SURFACE` | Live faces and nodes update in the deletion step. Nonzero EROSOP retains detached nodes. |
| `TIED_SURFACE_TO_SURFACE`, `TIED_NODES_TO_SURFACE`, `TIED_SHELL_EDGE_TO_SURFACE` | Reference projection of slave surface nodes, selected nodes or free shell edges |

The existing M3 plate path remains available via `model.contact`. For a single rectangular upper platen pushing on the solid mesh along Y, the reader preserves the legacy plate state, two-dimensional search, sampling and optional rigid-body coupling. Free impactors, general directions and multiple interfaces use the 3D path.

### Formulation and limits

[Reference setup](src/common/contact_setup.hpp) creates face ownership, canonical shared nodes and CSR incidence once. A face with two solid owners is exposed when exactly one survives. Its orientation and stiffness follow the survivor. A quad bordering two tetrahedra is split across their common diagonal. Self-contact excludes incident facets and their one-ring neighbors. A tie stores its facet, natural coordinates, interpolation weights and initial gap within a tolerance of the larger of 5% of the segment length and the contact skin. It uses a mass-weighted penalty with damping and transports the offset in the segment frame. A finite displacement jump is possible. Unmatched nodes remain free.

The [shared CPU and CUDA phases](src/common/contact_3d.hpp) hash expanded facet boxes in three dimensions. Oversized facets use a spill list. Each slave in a search pass selects one host with continuity across steps and deterministic tie breaking. Each contact card maintains separate history. Triangles use closest barycentric coordinates. Quads use bilinear Newton projection, constrained edge minima and a triangle fallback for folded or collapsed parameterizations. Search is discrete in time. Resolve travel across a facet with multiple steps for fast impacts.

* SOFT 0 uses the tributary share of `0.1 K A²/V` per facet corner. SOFT 1 uses `SOFSCL m_eff/Δt²`. The default uses the mass law for single surfaces. For other untied contacts it scales the bulk penalty by the geometric-to-arithmetic mean ratio of the two moduli when available. The step uses SFS or SFM and caps the local stiffness at `0.45 m_eff/Δt²`. Contact uses the unclipped integration step for stiffness.
* Shell skins default to half the section thickness on each side. SST/MST override full thickness. SFST/SFMT scale the default. BT and DT gate the interface. VDC sets the percentage of critical damping with an impulse cap. The friction spring rotates with the master and is limited by Coulomb friction with `μ = FD + (FS − FD) exp(−DC |v_t|)`. VC can cap the shear traction.
* Shape functions distribute the master reaction. A zero-net-force couple balances the moment of the finite gap. Rigid points contribute a resultant and a moment about the moving center of mass. Gather orders hit lists by slave index before nodal summation. Atomic scatters directly. All time-loop buffers are preallocated. The CUDA path updates the deletion flag, active faces, hash and histories on device.
* M8 reads SBOXID, MBOXID, SPR, MPR, PENCHK, VSF, ISYM and IADJ as metadata. It does not implement LS-DYNA box filtering, print selection or all optional card controls. The erosion surface pair uses two passes. M8 supports the bulk and mass penalty laws, without a separate LS-DYNA SOFT 2 segment-to-segment algorithm.

### Output and restart

`StructuralSample::contact_resultants` and `StructuralState::contact_resultants` hold world-frame forces in deck order. Reverse contributions are signed onto the declared slave side. For a single surface the sum over querying nodes may cancel. `StructuralResult::peak_contact_force` stores componentwise absolute peaks over the invocation. `exposed_contacts` flags interfaces with a nonzero hit on a previously internal face. CSV columns start at `contact_1_fx_n`, `contact_1_fy_n`, `contact_1_fz_n`. JSON `contact_interfaces` maps these one-based indices to deck IDs. Legacy plate columns keep their original meaning.

Structural checkpoint v5 adds friction springs, host IDs, rigid contact wrenches and interface forces. Deformable resisting forces include the contact contribution. The reader rebuilds static ties from the reference mesh and the active surface from saved deletion flags. It accepts compatible v1–v4 histories for models without general contact.

### M8 verification

[The CTest fixtures](tests/test_m8_contact_3d.cpp) reconstruct the four supplied R12 comparisons in SI with ELFORM 2 and 1 µs steps. The displacement tests use half-cosine ramps over 10 ms. The striker starts 0.5 mm above its target. The table reports CPU FP64 Gather results. Reference values and acceptance intervals came from the engineering brief. No R12 executable was run here.

| Measurement | Supplied comparison | OpenExplicit |
|---|---:|---:|
| Bar 1 / 2 final axial speed (m/s) | 0.205 / 9.795 | 0.115 / 9.885 |
| Bar 1 / 2 final transverse speed (m/s) | 1.644 / 0.356 | 1.643 / 0.357 |
| Peak axial force (kN) | 225.67, accepted 180–290 | 263.80 |
| Lower arm tip, minimum gap (mm) | tip below −0.30, gap ≥ −0.20 | −4.023, +0.023 |
| Combined root reaction / single-arm reaction | > 1.7 | 1.753 |
| Tied / monolithic root force (kN) | −153.90 / −153.49 | −152.89 / −154.45 |
| Largest tie displacement jump | continuous interface | 7.35 µm at 2 mm stroke |
| Striker final axial speed (m/s) | −13.22, accepted −25 to +15 | −12.78 |

The tests check free-body linear and angular momentum, both precisions, 1/4-thread Gather equality, Atomic, a frictional restart at 80 µs and an erosion restart at 500 µs. They inspect second-layer hosts directly after all 16 top-layer cells erode. Additional fixtures cover two rigid bodies, simultaneous shell and truss impacts, tie selection, both mixed-face diagonals, free-node retention and 289 nodes hitting a single large face. CUDA-enabled builds run backend comparisons. The local Apple Silicon results above cover CPU execution only.

## M7 structural elements

The [mixed example](examples/m7_mixed.k) combines shell skins, a solid, a frame, a truss, a cable, a rigid top and a discrete foundation. The [oscillator](examples/m7_sdof.k) needs only two nodes. Run both from the repository root.

```sh
./build/openexplicit --check-deck examples/m7_mixed.k --json check.json
./build/openexplicit --deck examples/m7_mixed.k --steps 47 --save-ckpt cut.bin
./build/openexplicit --deck examples/m7_mixed.k --threads 4 --load-ckpt cut.bin --vtk final.vtk
./build/openexplicit --deck examples/m7_sdof.k --sample-every 1 --csv sdof.csv
ctest --test-dir build -R test_m7 -V
```

### Shared nodes and time integration

Shells, beams, cables, trusses, discrete elements and point masses index `beam_x`. A repeated external NID across a solid and this domain creates a `SharedNode{solid,beam}`. Gather and Atomic finish element assembly before adding the two contributions. The six-DOF node advances once. Its displacement and velocity are copied to the solid after drift and the second kick. Both views expose the same combined mass and resisting force on that NID. Sum unique nodes or use `result.physical_mass`. Body loads use the selected parts' physical mass. Only shell and bending beam elements contribute nodal rotary inertia. A rigid attachment collects moments, forces and tributary masses once.

The automatic step takes the minimum over wave speeds and the discrete stiffness and damping bounds. A prescribed or fixed anchor can have zero mass. A free point connected only to discrete elements needs a point mass. Fixed `DT` overrides automatic selection. The initial assembly evaluates preload, dashpot velocity and cable tension before the first kick.

### Cards and conventions

| Cards | Interpretation |
|---|---|
| `*SECTION_SHELL`, `*ELEMENT_SHELL[_THICKNESS]` | Default ELFORM 2 is a four-node Belytschko–Tsay shell. ELFORM 4, a missing fourth corner or N3=N4 gives a C0 triangle. Thickness at the center is the mean of the active corner thicknesses. Element thickness overrides the section. SHRF defaults to 5/6 and NIP to 5. |
| `*CONTROL_SHELL`, `*HOURGLASS` | ESORT=1 promotes degenerate quads, also handled by default. WRPANG is retained as metadata. INTGRD=1 on the second card selects Lobatto integration for NIP 3–9. NIP 2 uses Gauss points to integrate bending exactly. The default is Gauss integration for NIP 2–9. Quad hourglass control uses IHQ=4 and QH=0.10 by default. IHQ 1–3 give viscous stabilization. |
| `*SECTION_BEAM` ELFORM 1 | The third node sets the local y direction. CST=0 uses TS1 for width and TT1 for depth. QR=2 uses 2×2 Gauss, QR=3 uses 3×3 Gauss, QR=4 uses 3×3 Lobatto, QR=5 uses 4×4 Gauss. For QR=0 the reader splits the rectangle into quadrants and uses 2×2 Gauss on each. This integrates the fully plastic moment exactly. The explicit QR=2 rule overestimates that limit by 15.47%. CST=1 uses TS1 and TT1 for outer and inner diameters. |
| `*INTEGRATION_BEAM` | A negative QR references a rule. ICST=1 and 5 generate I and box sections from width, flange thickness, depth and web thickness. Torsion uses thin-wall approximations. ICST=0 accepts up to 32 normalized single-material fibers with a net area fraction and relative weights. |
| `*SECTION_BEAM` ELFORM 2 and 3 | Form 2 uses four equivalent fibers matching A, ISS, ITT and a separate torsional J. This reproduces elastic resultants. Plastic response depends on the assumed fibers. Form 3 uses AREA and a signed axial engineering strain. |
| ELFORM 6, `*MAT_071` | Card 2 uses VOL in field 1 and CA in field 4. An omitted CA falls back to VOL. Positive VOL supplies the mass volume, otherwise it is CA times reference length. LCID ordinates are stress versus engineering strain. Force is prestress plus area times stress, clipped at zero. Positive TRAMP ramps F0 from zero. TMAX and LREAD are metadata. |
| `*ELEMENT_DISCRETE`, `*SECTION_DISCRETE` | DRO=0 follows the chord, DRO=1–3 project onto global X, Y or Z, including coincident nodes. VID=0 is supported. Card 2 is optional. S defaults to 1 and multiplies the material force. PF adds preload. S01 and S02 use constant stiffness and viscosity. S04 and S05 use displacement and rate curves. S08 uses an envelope with unloading stiffness and permanent set. |
| `*ELEMENT_MASS[_NODE_SET]` | Each selected node receives the specified mass. Fixed-width fields are I8, I8, E16, I8. |

The [shell kernel](src/common/shell.hpp) works in the current center frame. It transfers corner velocity through each signed warp arm and applies the transpose correction to moments. Edge shear gaps, projected quad hourglass modes and a penalty on drill rotation relative to membrane spin stabilize the element. Each layer has its own plane-stress state. MAT_003 and MAT_024 use a normal-strain Newton correction and support rate dependence. A failed point loses stress. Failure of every point removes the shell resistance and its pressure and blast loads. Mass is retained. The layer, tangent rank, bending patch and [twisted cantilever](https://help.altair.com/hwsolvers/os/topics/solvers/os/twisted_cantilever_beam_verification_r.htm) checks are in [m7_shell.hpp](tests/m7_shell.hpp).

Checkpoint v4 saves layer histories, stabilization terms, deletion and scaling, section fibers, axial reference lengths, discrete history and the existing contact, blast and rigid states. It accepts compatible v1–v3 files with the same topology and precision. A deck that previously split one physical NID into independent solid and beam nodes must be restarted from a new initial state. VTK merges shared points at `X0 + u`. Solids precede beam and discrete lines, then quads and triangles. A rigid-only deck exports its moving mass points as vertices. The CSV `probe_ux_m` and corresponding force columns refer to the first active six-DOF node by default. The force columns store resistance including M8 contact reactions.

### M7 verification

[The M7 test](tests/test_m7_shells_cables_discrete.cpp) reconstructs the supplied R12 cases. The results below are CPU Gather results on Apple Silicon. No R12 executable was run. Both precisions also exercise four threads, Atomic and binary restart. CUDA-enabled builds run the backend comparisons.

| Measurement | LS-DYNA R12 | FP64 | FP32 | Tolerance |
|---|---:|---:|---:|---:|
| Quad4 tip Fz (N) | −174.81 | −168.762 | −168.768 | 6% |
| Tri3 tip Fz (N) | −138.46 | −134.164 | −134.162 | 12% |
| Rectangular beam tip Fz (N) | −34,293.3 | −33,144.9 | −33,179 | 5% |
| Cable extension Fx (N) | −153,620 | −154,600 | −154,599 | 1.5% |
| Cable shortening Fx (N) | 0 | 0 | 0 | 1e−6 N |
| Truss tension / compression Fx (N) | ∓56,822.7 | ∓56,840 | ∓56,840 | 0.5% |
| Oscillator maximum (mm, `LCTM=5 µs`) | 2.8742 | 2.87400 | 2.87400 | 0.1% |
| Oscillator minimum (mm, `LCTM=5 µs`) | −2.3551 | −2.35515 | −2.35515 | 0.1% |
| Oscillator at 25 ms (mm, `LCTM=5 µs`) | 1.9209 | 1.92041 | 1.92042 | 0.1% |

The cantilevers use a clamped root, a free in-plane tip, SHRF=5/6, β=1, a 1 µs step and a half-cosine displacement tabulated at 10 kHz. The beam uses QR=2. Fz is the negative sum of internal forces at the driven tip. With 100 kHz tables the FP64 results change to −161.16 N, −163.96 N and −31.55 kN respectively. These instantaneous reactions are sensitive to the acceleration jumps at the interpolation knots. The plates stay elastic under this stroke. Both refined plate values are close to the elementary bending estimate of −160 N. Separate material tests exercise yielding and failure.

**Oscillator timestep note.** In LS-DYNA R12, `DTINIT` on `*CONTROL_TIMESTEP` sets only the first cycle's step (allowing an uncapped discrete spring-mass system to jump to ~2.2 ms steps / 65 cycles total, giving `2.8696 / -2.3231 / +1.9681 mm` at `t = 24.46 ms`), whereas capping the R12 step to `DT = 5.0 µs` via `LCTM` (Field 6, `5,001` cycles) yields `2.8742 / -2.3551 / +1.9209 mm` (`t = 24.995 ms`), matching both the exact analytical solution `exp(-20t) sin(√99600 t) / √99600` (`1.920629 mm` at `25 ms`) and OpenExplicit (`1.92041 mm`, max error `0.000679 mm` across all 5,000 samples) within `0.026%`.

## M6 dynamic materials and loads

The [SI panel example](examples/m6_rc_panel.k) couples two selectively integrated CSCM bricks and two MAT_024 beam elements. The blast travels toward the top face. The bottom face has an absorbing boundary. This small case exercises the solver and restart path. Its coarse discretization is unsuitable for estimating structural capacity.

```sh
./build/openexplicit --check-deck examples/m6_rc_panel.k
./build/openexplicit --deck examples/m6_rc_panel.k --prec fp64 --threads 1 --steps 1100 --save-ckpt panel.bin
./build/openexplicit --deck examples/m6_rc_panel.k --prec fp64 --threads 4 --steps 1400 --load-ckpt panel.bin --vtk panel.vtk
ctest --test-dir build -C Release -R test_m6_dynamic_blast --output-on-failure -V
```

### Materials and erosion

- `*MAT_024` / `*MAT_PIECEWISE_LINEAR_PLASTICITY` accepts LCSS, inline EPS/ES pairs or SIGY and ETAN, in that order. Hardening curves must start at zero plastic strain. The final slope continues beyond the last point. LCSR overrides Cowper–Symonds, and rate curves hold their endpoint values. For VP=0 the steel update scales the current yield surface with the full symmetric rate, √(2 d:d / 3). The same update supports SRC and SRP on `*MAT_003`. FAIL and FS apply to equivalent plastic strain at a solid point or beam fiber.
- `*MAT_072R3` reads LCRATE from field 6 of card 3. A curve with a negative branch uses negative rates in tension. The enhancement factor is at least one and scales the pressure axis, deviatoric strength and tensile cutoff.
- `*MAT_CSCM_CONCRETE` uses a control card, PRED, then FPC, DAGG, UNITS. Nonpositive DAGG selects 19 mm. The unit indices 0 through 4 select GPa/mm/ms, MPa/mm/ms, MPa/mm/s, psi/in/s and Pa/m/s. Use consistent density, geometry, time and loading throughout the deck. The model converts the generated constants only. `*MAT_CSCM` and `*MAT_159` accept explicit shear, Rubin, cap, fracture energy and rate cards. The [CSCM implementation](src/common/cscm.hpp) uses the [FHWA equations](https://www.fhwa.dot.gov/publications/research/infrastructure/pavements/05062/chapt2b.cfm), a moving cap, a closest-point iteration over pressure and Lode angle, Duvaut–Lions relaxation, and a crack-band length of ∛V₀. The local integration uses at most 256 substeps per cycle. PRED initializes damage. ERODE above 1 requires both damage ≥ 0.99 and maximum logarithmic strain ≥ ERODE − 1.
- `*MAT_ADD_EROSION` checks MXPRES, MNPRES, SIGP1, SIGVM, MXEPS, MNEPS, EFFEPS, VOLEPS, EPSSH and FAILTM on solids. Zero and EXCL omit a criterion. Pressure is positive in compression. VOLEPS uses signed log volume change, EPSSH the largest principal strain difference. EFFEPS uses equivalent plastic strain for steel and CSCM, and effective logarithmic strain otherwise. NCS counts simultaneous criteria. NUMFIP selects how many failed points delete the cell, with a default of one. For eight-point solids, 4, −50 and 0.5 all select four points. Partial failures persist. The solver retains lumped mass after deletion.

### Excitation and boundaries

- Use `*LOAD_SEGMENT` or `*LOAD_SEGMENT_SET` with `*SET_SEGMENT`. List the nodes with an outward normal. A positive pressure acts inward on the current area. Repeat the third node as the fourth for a triangle. AT delays the start of the curve. A mapped face becomes inactive when its last owning solid erodes.
- `*LOAD_NODE_POINT` and `*LOAD_NODE_SET` accept global force DOFs 1–3 and moment DOFs 5–7 on nodes with rotations. Rigid forces act at the rotating lever arm. `*INITIAL_VELOCITY` supports a node set, exempt set and `*DEFINE_BOX`. `*INITIAL_VELOCITY_NODE` sets individual rates. `*INITIAL_VELOCITY_GENERATION` selects all parts (0), a part set (1), a part (2) or a node set (3). Use global axes and PHASE=0. Rigid bodies project the initial velocities using mass and inertia.
- `*BOUNDARY_NON_REFLECTING` requires one adjacent deformable solid per face. AD=0 and AS=0 enable the longitudinal and shear impedances independently. Each half-kick uses current nodal velocities, physical density and initial elastic wave speeds.
- `*LOAD_BLAST_ENHANCED` with `*LOAD_BLAST_SEGMENT[_SET]` evaluates the positive phase of a stationary hemispherical (1) or free-air (2) burst. NIDBO selects the reference location of a node. The code fits pulses using the reference centroid and normal, then follows the moving area vector. The surface fits cover Z from 0.06 to 40 m/kg⅓. The [free-air table](src/common/conwep_blast.hpp) samples the [Kingery–Bulmash coefficients in ARL-TR-1310](https://ntrl.ntis.gov/NTRL/dashboard/searchResults/titleDetail/ADA322344.xhtml) at 90 geometric grid points from 0.37 to 100 ft/lbm⅓. The original electronic 90-row table was unavailable for a row-wise comparison. Near-field durations at the low end of the surface fit are particularly sensitive to extrapolation. Out-of-range faces and unsupported burst modes are rejected.
- Blast UNIT=2 uses kg/m/s/Pa. UNIT=1 uses lbm/ft/s/psi, 4 uses g/cm/µs/Mbar, 5 uses multipliers into lbm/ft/ms/psi, 6 uses kg/mm/ms/GPa and 8 uses g/mm/ms/MPa. **M6 maps both 3 and 7 to Mg/mm/s/MPa**. Check existing decks before import, since [LS-DYNA's unit table](https://lsdyna.ansys.com/wp-content/uploads/2025/02/LS-DYNA_Manual_Volume_I_R13.pdf#page=3023) assigns 3 to inch-based units. Card 2 accepts DEATH in column 6 with NEGPHS=0 or 1, or in column 7 in the M6 layout.
- The sampled `applied_fx`, `applied_fy`, `applied_fz` resultant includes pressure, impedance, nodal and rigid forces. It excludes gravity, contact and internal resistance. The solver uses deck units throughout. The legacy output column names assume SI.

### M6 regression results

These are AppleClang Release CPU FP64 results from [the M6 tests](tests/test_m6_dynamic_blast.cpp) using reconstructed decks and supplied R12 reference values. Both CPU precisions check the same acceptance bands. The reference values cover selected paths. General multiaxial CSCM response and the full scaled-distance range have no independent R12 validation here.

| Observable | R12 | OpenExplicit |
|---|---:|---:|
| CSCM compression, peak / end (MPa) | −40.11 / −37.66 | −40.28 / −38.35 |
| CSCM tension, peak / end (MPa) | 2.95 / 1.29 | 3.00 / 1.30 |
| CSCM compression at 250/s, peak (MPa) | −65.27 | −66.93 |
| MAT_024 at 2/s and 250/s, end (MPa) | 596.84 / 941.83 | 587.65 / 924.23 |
| MAT_003 at 2/s and 250/s, end (MPa) | 418.19 / 664.01 | 414.54 / 648.33 |
| Free air, normal, arrival / peak / impulse (ms, MPa, Pa·s) | 0.998 / 6.192 / 1335.0 | 0.998 / 6.187 / 1329.71 |
| Free air, 45°, same units | 0.998 / 3.872 / 947.65 | 0.998 / 3.872 / 944.98 |
| Surface, normal, same units | 0.882 / 9.868 / 2109.78 | 0.882 / 9.885 / 2105.09 |
| End / peak mechanical energy, free / absorbing | 0.997 / 0.0745 | 0.99985 / 0.00074 |

The wave test uses a 1 µs grid, zero bulk viscosity and kinetic plus recoverable elastic energy. The absorbing end returns substantially less energy than the supplied R12 case. The test checks the requested retention and absorption thresholds.

Structural checkpoint v3 stores the pulse parameters, all point histories, latched failures and the FP64 clock. The same deck reconstructs the load curves, owner lists and impedances. Changes to these inputs invalidate the checkpoint. The test checks byte equality across one and four CPU threads and across mid-pulse restart. CUDA builds add backend comparisons and a CUDA restart check.

## M5 input and compatibility

```sh
./build/openexplicit --check-deck main.k --json compatibility.json
./build/openexplicit --deck main.k --threads 4 --vtk final.vtk --json final.json
```

The [preprocessor](src/io/k_preprocessor.hpp) streams nested files, resolves quoted paths from the including file and include search directories, and rejects cycles. Parameter names are case-insensitive. Local parameters go out of scope when their file ends. Fixed-width fields are sliced before looking up `&name` or `&-name`, so the value cannot change the width of the next column. Expressions accept arithmetic, parentheses, powers (`**` or `^`), trigonometric functions, `atan2`, `sqrt`, `abs`, `exp`, `log`, `min` and `max`.

[check_k_deck](src/io/k_reader.hpp) parses the cards and counts nodes, solid, shell, beam, discrete and mass records, parts and curves before deletion. The CLI returns 0 for compatible syntax and keywords, 2 for unsupported keywords or element formulations and 1 for input errors. JSON includes counts by keyword and each blocker's file, line and reason. Only the explicit output and control allowlist in `Keyword::support` is ignored. The checker also accepts model fragments. `load_k_deck` resolves cross-references and geometry and rejects unsupported physics. A clean keyword report alone cannot establish numerical suitability.

## M5 solid domain

The structural solver accepts arbitrary mixtures of the following formulations. Use `mesh.forms[e]` to select one per element before calling `mesh.build_adjacency()`. An empty vector selects ELFORM 1. The connectivity still reserves eight slots per element. The builder sets unused slots to −1 and excludes them from node adjacency.

| ELFORM | Form | Material updates per cell | VTK cell |
|---|---|---|---|
| 1 | `Hex8_1Pt` with stiffness hourglass control | 1 | 12 |
| 2 | `Hex8_8Pt` with center dilatation | 8 | 12 |
| 10 | `Tet4_1Pt` | 1 | 10 |
| 13 | `Tet4_NodalPressure` with material-specific nodal averaging | 1 | 10 |
| 15 | `Wedge6_2Pt` with mean dilatation | 2 | 13 |

`solid_materials` holds material configurations. `solid_material_id[e]` selects the configuration, and `model.cfg` supplies global integration controls. Models with an empty table continue to use `cfg` for material properties. The reader groups cells by form and material, preserves the external EIDs in `solid_ids`, and reorders inline initial histories with the cells. `state.solid_ip_state` stores the individual integration point histories for forms 2 and 15 in element order. `state.solid_state` stores volume-averaged stresses for those cells. Structural checkpoints include all these histories and the rigid states. The v4 loader accepts compatible version 1, 2 and 3 files.

The signed accelerations in `load_body_x`, `load_body_y` and `load_body_z` include the negative sign of the deck's base acceleration. For `*LOAD_BODY_PARTS`, only the selected parts' physical mass participates, even at shared nodes. In the C++ API, assign the part IDs to `part_sets[psid]` and set `load_body_psid`. Each `SectionPlane{point,normal,psid}` in `section_planes` uses a normalized reference normal. The deck supplies a point and a second point on that normal. A zero PSID selects all elements. Samples contain the legacy `section_y` cuts first, then the general planes.

## M5 regression cases

The original M5 R12 input files were unavailable. The figures below compare reconstructed CPU FP64 tests with the supplied target values. The [column test](tests/m5_column.hpp) uses an 80 × 240 × 80 mm specimen, 2 × 11 × 2 cells, one steel layer followed by five layers each of 40.43 and 55 MPa concrete, damping 200 s⁻¹ and a 101-point quintic stroke. The mesh and hourglass coefficient were selected after comparison with the targets. With QM = 0.025 the peak and final reactions were 282.07 and 207.80 kN, against targets of 274.7 and about 206 kN. The corresponding section forces were 281.90 and 207.78 kN. Changing QM alone to 0.05 gave 300.79 and 267.55 kN in the trial. These values document parameter sensitivity. Independent validation requires the original specimen, mesh, controls and force histories.

The [bending test](tests/m5_solids.hpp) uses 2 × 10 × 2 bricks or conforming splits of each brick into two prisms or six tetrahedra. It fixes the base and applies a 10 mm transverse displacement in 10 ms. J2 inputs are E = 200 GPa, ν = 0.30, yield strength 300 MPa, tangent modulus 1 GPa, β = 0.5 and density 7800 kg/m³.

| ELFORM | Base shear, CPU (kN) | Supplied R12 (kN) |
|---|---:|---:|
| 2 | 32.95 | 31.39 |
| 15 | 33.11 | 33.20 |
| 10 | 115.84 | 111.29 |
| 13 | 44.49 | 44.66 |

## M3d residual capacity

The [RC column builder](src/common/rc_column.hpp) and [Python generator](tools/gen_m3d_rc_column_deck.py) share three default specimens. Run the same pushdown through the built-in model and the keyword reader with these commands.

```sh
./build/openexplicit --rc-column crater --threads 4 --csv native.csv --sample-every 1
python3 tools/gen_m3d_rc_column_deck.py --preset crater --out rc_crater.k
./build/openexplicit --deck rc_crater.k --threads 4 --csv deck.csv --sample-every 1 --vtk crater.vtk
```

The default 160 × 480 × 160 mm column has a fixed base, 40 mm concrete cubes, four 16 mm longitudinal bars and five 8 mm hoops. The 6.28 kg loading plate travels 4 mm in 15 ms along a quintic smooth step tabulated at 101 points. The first 0.5 mm closes the initial gap. The plate can rotate about Z. Negative rotation moves the +X edge down. In the C++ API, pass an [`RCColumnSpec`](src/common/rc_column.hpp) to `make_rc_column<double>(RCDamagePreset::Crater, spec)` to change the mesh, cage cover, hoop spacing in layers, stroke, timing, clearance or initial damage.

| Preset | Concrete on the +X side | Peak normal reaction (kN) | Final RZ (rad) | Final steel share at mid-height |
|---|---|---:|---:|---:|
| `intact` | 192 intact elements in all | 1652.75 | ≈ 0 | 25.31% |
| `pre_damaged` | 48 of 192 cells start at λ = 0.00035 between Y = 120 and 360 mm | 1536.41 | −0.002733 | 28.78% |
| `crater` | 32 cells removed between Y = 160 and 320 mm, leaving 160 | 856.98 | −0.011158 | 48.96% |

These are OpenExplicit CPU FP64 verification results. All 68 beams remain present in each specimen. CBIS points in the crater have no host. Steel share is the rebar axial force divided by the sum of both compressive forces at Y = 240 mm. The solver tracks the peak over every cycle in the current invocation, independently of the CSV interval. For a split run, take the larger peak from the two invocations.

For an independent R12 comparison, run `lsdyna_mpp_sp_msmpi.exe i=rc_crater.k` in a separate directory. The generated deck requests RCFORC, SPCFORC, RBDOUT and SECFORC at 10 µs intervals. Section IDs 101–103 report concrete and 201–203 reinforcement at Y = 120, 240 and 360 mm. Align the output times and force signs before comparing peaks. The tests compare OpenExplicit's generated-deck and built-in paths. An external R12 run remains unverified.

Two details matter when importing other decks.

- The generated plate fixes X and Z with `CON1=6` and uses `CON2=0` with explicit zero motions for RX and RY. The reader follows the supplied deck convention that `CON2=0…3` leaves RZ free and `4…7` locks RZ. [R12 Vol. II, p. 2-206](https://lsdyna.ansys.com/wp-content/uploads/2025/02/LS-DYNA_Manual_Volume_II_R12.pdf#page=272) defines 3 as a Z lock and 4 as an X/Y lock. Check these two values when transferring a plate.
- The generator places `VOLEPS` in field 6 of the first `*MAT_ADD_EROSION` card, following [R12 Vol. II, p. 2-67](https://lsdyna.ansys.com/wp-content/uploads/2025/02/LS-DYNA_Manual_Volume_II_R12.pdf#page=133). Field 5 selects effective strain. The legacy compact K&C layout with five fields, a fifth value above 1 and a positive MXEPS still selects VOLEPS.

## M4 execution and file formats

`--threads 1` is the default. Use a positive count, `0` or `auto` to select the CPU pool size. The latter two use hardware concurrency with a minimum of one thread. Both the bar solver and the coupled solver keep the Gather reduction order fixed. Atomic scatter can change the low bits of a sum. The thread count is independent of checkpoint compatibility.

```sh
./build/openexplicit --deck rc_crater.k --steps 4500 --threads 1 --save-ckpt split.bin
./build/openexplicit --deck rc_crater.k --load-ckpt split.bin --threads 4 --json final.json --vtk final.vtk
```

The reader uses SI units. A third beam node supplies a director. Contact and beam-in-solid coupling operate on the corresponding domain. The legacy top plate uses a dedicated interface. General contact cards use the [M8 interface list](#m8-general-3d-contact).

The reader accepts comma-separated and fixed-width cards, delayed references and noncontiguous external IDs. Supply topology and materials alongside any `*INITIAL_STRESS_SOLID`, `*INITIAL_STRESS_BEAM` or `*INITIAL_STRESS_SHELL` records. Omitted records start unstressed. In-memory histories are indexed in deformable element order and participate in the checkpoint fingerprint. The separate file-based history API below still expects complete records.

```cpp
#include "io/k_reader.hpp"
#include "io/vtk_writer.hpp"
#include "cpu/structural_cpu.hpp"

void run_deck(const std::string& path) {
    fhy::DeckInfo info;
    auto model = fhy::load_k_deck<double>(path, &info);
    model.cfg.threads = 4;
    auto result = fhy::solve_structural_cpu(model);
    fhy::write_vtk_unstructured("final.vtk", model, result.state);
}
```

The [VTK writer](src/io/vtk_writer.hpp) exports the deformable grid in legacy ASCII format. Points already include the reference translation and physical displacement. Applying a second warp by the displacement vector would double the displacement. Mixed solids precede lines and shell faces. Dead cells retain their connectivity with `alive=0` and zero pressure and von Mises stress. The damage scalar stores K&C delta, active CSCM damage, J2 equivalent plastic strain or the maximum beam or shell point plastic strain. The bar overload takes a mesh, configuration and checkpoint.

The CSV and JSON mid-section values use the middle entry of the section list (upper middle for even counts). Without section planes they are zero. The terminal table uses mm and kN, and machine-readable files use SI units. Loop timing excludes setup and final state export. Elapsed wall time includes parsing, checkpoint I/O and VTK output through the start of reporting.

## M5 rigid bodies and nodal clusters

Each [`RigidBodySpec`](src/common/rigid_body.hpp) defines one body. The reader merges slave parts into their master before computing the center of mass and inertia. Rigid solids supply point masses at their corners. A rigid circular beam contributes half its mass at each end and adds its mass times D²/16 to the scalar `rotary_inertia`. Shared nodes, extra nodes and `*CONSTRAINED_NODAL_RIGID_BODY` (CNRB) members also contribute the physical mass of their attached deformable elements, including beam rotary inertia. A deformable node can belong to one body. The body controls its member velocities and displacements. Apply rigid constraints and motions directly to the body.

For example, this C++ model moves all nine top nodes as a rigid cap through 1.2 mm in 15 ms.

```cpp
#include "cpu/structural_cpu.hpp"

int main() {
    using namespace fhy;
    StructuralModel<double> m;
    m.solid = make_bar<double>({2,9,2,0,.08,.36,.08});
    auto& cap = m.rigid_bodies.emplace_back();
    cap.pid = 200;
    for (int n=0; n<m.solid.node_count(); ++n)
        if (m.solid.bc[n]&Top) cap.solid_nodes.push_back(n);
    cap.locks = rigid_locks(6,7);
    cap.motions.push_back({1,2,{{0,0},{.015,-.0012}}});
    m.cfg.tend = .015;
    auto result = solve_structural_cpu(m);
    return result.state.rigid_bodies[0].u_cm.y == -.0012 ? 0 : 1;
}
```

Use zero-based solid and beam indices in `solid_nodes` and `beam_nodes`. Standalone point entries take a position, mass and optional gravity-participating mass. Body loads and motions use global axes 0–2 for translations and 3–5 for rotations. The corresponding deck DOFs are 1–3 and 5–7. For [global SPC codes](https://lsdyna.ansys.com/wp-content/uploads/2025/02/LS-DYNA_Manual_Volume_I_R12.pdf#page=935), `rigid_locks(CON1,CON2)` translates the two direction codes into a bit mask. The example locks X, Z and all rotations. The dedicated M3 contact plate retains its Y/RZ integrator and card conventions. For a legacy plate coupled to rigid loads or attachments, the reader sets `contact_body` to the body's index. The contact search then follows the quaternion and transfers the force and full moment about the body center.

`RigidMotion{axis,vad,curve,birth,death}` prescribes velocity (0), acceleration (1) or displacement (2). The motion overrides the axis lock during its active interval. Steps end at each birth and death even with a fixed nominal timestep. When the motion ends, a locked axis holds position and a free axis resumes force-driven motion. For a purely rigid model with no element CFL limit, the default nominal step is `cfg.tend / 1000`. Set `cfg.dt` explicitly for timestep refinement.

`result.state.rigid_bodies` and each sample's `rigid_bodies` follow model order. They store FP64 center displacement and velocity, global angular velocity, a normalized scalar-first quaternion mapping body vectors to world vectors, and integrated global spin components. Use the quaternion for orientation. The force and moment fields give the applied loads minus the member resistances at the second kick. A compressed top cap therefore reports a positive Y force. Checkpoints preserve these states. The [rigid tests](tests/m5_rigid.hpp) check the merged two-block solution and track rotational kinetic energy and the world angular momentum vector throughout an asymmetric free spin.

## Coupled example

This example presses a plate onto a 40 × 60 × 40 mm concrete prism containing three 20 mm rebar elements. The bar and plate coordinates share the mesh's local frame. All inputs use SI units.

```cpp
#include "cpu/structural_cpu.hpp"
#include <iostream>

int main() {
    using namespace fhy;
    StructuralModel<double> m;
    m.cfg.material = MaterialModel::KCConcrete;
    m.solid = make_bar<double>({2,3,2,0,.04,.06,.04});
    m.beam_x = {{.006,0,0},{.006,.02,0},{.006,.04,0},{.006,.06,0}};
    m.beams = {{0,1},{1,2},{2,3}};
    m.beam_bc = {FixY,0,0,0};
    m.cbis = true;
    m.contact = true;
    m.plate = {{-.004,.07,0},{.03,.01,.03},5,.02,true};
    m.plate_uy = {{0,0},{.0004,-.0002}};
    m.damping_global = {{0,15},{.00023,90}};
    m.load_body_y = {{0,-9.81}};
    m.dt2ms = -3e-6;
    m.section_y = {.015,.035};
    m.cfg.tssfac = .55;
    m.cfg.sample_every = 7;
    m.cfg.steps = 71;
    auto first = solve_structural_cpu(m);
    save_structural_checkpoint("coupled.bin",first.state);
    m.cfg.steps = 173;
    auto state = load_structural_checkpoint("coupled.bin",m);
    auto final = solve_structural_cpu(m,&state);
    for (const auto& s : final.samples) {
        const auto& cut = s.sections.front();
        std::cout << s.time << ' ' << s.plate.theta_z << ' '
                  << cut.concrete_axial_force << ' ' << cut.rebar_axial_force << '\n';
    }
}
```

For CUDA include `gpu/structural_gpu.hpp` and call `solve_structural_gpu`. Reference preprocessing builds the CSR lists, masses, candidate faces and original CBIS hosts on the CPU. The GPU keeps all fields and histories resident throughout stepping. The host checks the clock and collects requested samples in batches of up to 128 steps. It downloads the full state once at the end.

## Model conventions

- Node and element indices are zero-based. Solids use corner-major connectivity. `beam_x`, plate center and section coordinates all exclude `Mesh::origin_y`. Supply solids, beams, rigid bodies or a combination. Each beam has its own material and an optional global vector `orient` pointing toward local y.
- The default circular beam has diameter 16 mm, density 7800 kg/m³, E = 160 GPa, ν = 0.3, yield stress 410 MPa, tangent modulus 1.5 GPa, β = 0.5 and failure strain 0.14. Each end receives half the mass with scalar rotary inertia equal to its mass times D²/16. The four local fibers each carry A/4. A failed fiber carries no force. All four must fail to delete the beam.
- Set `solid_bc` and `beam_bc` using bitwise combinations of `FixX`, `FixY`, `FixZ` and, for beams, `FixRX`, `FixRY`, `FixRZ`. An empty solid mask inherits the mesh's bottom Y and X/Z locks. The Top flag alone leaves the surface free. A motion entry such as `m.beam_motion.push_back({3,1,{{0,0},{.02,-.004}}})` overrides the corresponding fixity. Axes 0–2 specify translations and 3–5 give integrated global angular rates in radians. Reference displacements start at zero. A nonzero initial nodal displacement is applied in the first drift.
- Curves use strictly increasing times, linear interpolation and constant extrapolation. A velocity-only plate curve is integrated to obtain its displacement. If both plate curves are given, displacement controls geometry and velocity controls relative rates. `damping_global` overrides `cfg.damping`. Gravity multiplies physical nodal mass. Physical mass includes rigid point masses and the deformable domain. Added mass is reported for the deformable domain. The prescribed plate has its own mass and Izz.
- With automatic stepping, each live element updates its CFL estimate every step. A negative `dt2ms` increases an element's retained mass ratio to at least `(|dt2ms| / dt_element)^2`. The automatic step is at least `cfg.tssfac * |dt2ms|` except when clipped to the end time. A positive `cfg.dt` explicitly selects a fixed step. Deleted elements retain nodal inertia.
- CBIS uses each unique end node plus `ncoup` equally spaced interior points per element (default 2). Half-segment tributaries at the endpoints share the physical beam mass without changing the mass matrix. A shared face uses the lowest containing EID. Deletion removes that host permanently. A shared beam node retains only surviving incident tributaries.
- The M3 plate uses reference upward faces and their current positions. Erosion exposes underlying faces. Plate `nx,nz` count bottom sampling intervals. `plate.force` is the world resultant, `plate.normal_force` the scalar normal reaction and `plate.friction_force` the world tangential vector. The Coulomb bound applies to that vector. A tilted normal contributes to the total horizontal force. `theta_z` is in radians and `omega_z` is staggered at the half step.
- A cut projects the resisting forces at the positive-side nodes of each intersected element onto the normal and negates their sum, giving positive compression. A node exactly on the plane belongs to the lower side. The values include the solid's viscosity and hourglass resistance. Use interior cuts. An oblique element is treated as a discrete cut through its connectivity.
- Set `initial_stress_solid` for M3a K&C cards and `initial_stress_beam` for [R12 beam cards](https://lsdyna.ansys.com/wp-content/uploads/2025/02/LS-DYNA_Manual_Volume_I_R12.pdf#page=2601). They may name the same file. Supply exported coordinates and one record per element. Beam EIDs default to index + 1 or use `beam_ids`. The beam reader supports RULE 2, NPTS 4, LOCAL 0, LARGE 1, NHISV 5, NAXES 12. It reconstructs the trace-free backstress and accepts two transverse directors per end in node-major or director-major order. Tests use synthetic fixed-width and free-format records. A native R12 export still needs verification.
- Binary restart uses the same precision and native little-endian record layout. It restores forces, deletion flags, mass ratios, beam directors and fibers, all solid history, plate motion and tangential springs. Reference bindings are reconstructed from the checked input model. `cfg.steps` or `cfg.tend` is an absolute target. Use a step boundary for exact splits. A time-clipped partial run can have a different integration grid. Probes, cadence and assembly mode may change. Gather uses fixed summation order. CUDA Atomic summation can vary in the last bits.

## Checks and reference comparison

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --parallel 4
ctest --test-dir build -C Release -V
```

The CPU FP64 results below use the input geometry and time curves from the R12 comparison cases. R12 numbers are the supplied references. These results do not include a fresh LS-DYNA run. The new CUDA comparisons compile conditionally when CMake finds CUDA and require an NVIDIA device for execution.

| Quantity | OpenExplicit | Reference |
|---|---:|---:|
| Cantilever elastic stiffness / (3EI/L³) | 1.00379 | 1 |
| Cantilever reaction, moment at 15 mm | 1839 N, 355.1 N·m | 1807 N, 355 N·m |
| Pinned column maximum over all steps | 48.69 kN at 5.21 ms | requested 33.5–38.5 kN |
| Pinned column maximum on 0.4 ms output grid | 48.69 kN | full R12 series unavailable |
| Pinned column maximum on 2 ms print grid | 34.73 kN | supplied 35.98 kN |
| Pinned column force at 4 mm shortening | 15.88 kN | 16.99 kN |
| Three composite axial stiffness cuts | 400.16–402.02 MN/m | 400.85 MN/m |
| Eccentric plate final rotation | +0.1939 rad | positive |
| Maximum tangential / normal force | 0.3000 | ≤ 0.3 |
| Maximum absolute global horizontal resultant / normal force | 0.3780 | includes tilted normal |

**The full-resolution buckling maximum exceeds the requested interval.** The reference driver requests SPCFORC every 0.4 ms and prints every fifth record in a 20 ms run. Only the printed cadence misses the transient near 5.2 ms. The CTest checks the printed comparison, the post-buckling force, and convergence of the full peak when halving the time step. Reducing TSSFAC from 0.8 to 0.2 changes the maximum from 48.695 to 48.700 kN. A comparison against the full R12 SPCFORC history is still open.
