# OpenExplicit structural solver

The C++17 library entry points are [solve_structural_cpu](src/cpu/structural_cpu.hpp) and [solve_structural_gpu](src/gpu/structural_gpu.hpp). Both accept [StructuralModel<T>](src/common/structural_model.hpp) with `T = float` or `double`. Link `fhy_cpu` or `fhy_gpu` as appropriate. The CLI uses this solver for `--rc-column` and `--deck`.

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
- The generator places `VOLEPS` in field 6 of the first `*MAT_ADD_EROSION` card, following [R12 Vol. II, p. 2-67](https://lsdyna.ansys.com/wp-content/uploads/2025/02/LS-DYNA_Manual_Volume_II_R12.pdf#page=133). The reader also accepts field 5 when field 6 is absent or zero. R12 uses field 5 for effective strain, so check decks using that criterion.

## M4 execution and file formats

`--threads 1` is the default. Use a positive count, `0` or `auto` to select the CPU pool size. The latter two use hardware concurrency with a minimum of one thread. Both the bar solver and the coupled solver keep the Gather reduction order fixed. Atomic scatter can change the low bits of a sum. The thread count is independent of checkpoint compatibility.

```sh
./build/openexplicit --deck rc_crater.k --steps 4500 --threads 1 --save-ckpt split.bin
./build/openexplicit --deck rc_crater.k --load-ckpt split.bin --threads 4 --json final.json --vtk final.vtk
```

[load_k_deck](src/io/k_reader.hpp) reads a single file in SI units. The supported subset covers Hex8 solids with a common elastic, J2 or K&C material, circular two-node beams with per-part material and diameter, and a single rigid plate. Deformable parts can have distinct IDs. A third beam node supplies a director. The built-in contact and beam-in-solid models act on the whole corresponding domain. Part and beam sets do not restrict those interactions. Use tabulated `*DEFINE_CURVE` data. Includes, curve expressions and general LS-DYNA options are outside this subset. Unrecognized keywords are skipped.

The reader accepts comma-separated and fixed-width cards, delayed references and noncontiguous external IDs. Supply topology and materials alongside any `*INITIAL_STRESS_SOLID` or `*INITIAL_STRESS_BEAM` records. Omitted records start unstressed. In-memory histories are indexed in deformable element order and participate in the checkpoint fingerprint. The separate file-based history API below still expects complete records.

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

The [VTK writer](src/io/vtk_writer.hpp) exports the deformable grid in legacy ASCII format. Points already include the reference translation and physical displacement. Applying a second warp by the displacement vector would double the displacement. Hexahedra precede beam lines. Dead cells retain their connectivity with `alive=0` and zero pressure and von Mises stress. The damage scalar stores K&C delta, J2 equivalent plastic strain or the maximum beam fiber plastic strain. The bar overload takes a mesh, configuration and checkpoint.

The CSV and JSON mid-section values use the middle entry of the sorted, deduplicated section list (upper middle for even counts). Without section planes they are zero. The terminal table uses mm and kN, and machine-readable files use SI units. Loop timing excludes setup and final state export. Elapsed wall time includes parsing, checkpoint I/O and VTK output through the start of reporting.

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

- Node and element indices are zero-based. The solid uses the existing corner-major Hex8 connectivity. `beam_x`, plate center and section coordinates all exclude `Mesh::origin_y`. Supply solids, beams or both. Each beam has its own material and an optional global vector `orient` pointing toward local y.
- The solid uses one `SolverConfig` material. The default circular beam has diameter 16 mm, density 7800 kg/m³, E = 160 GPa, ν = 0.3, yield stress 410 MPa, tangent modulus 1.5 GPa, β = 0.5 and failure strain 0.14. Each end receives half the mass with scalar rotary inertia equal to its mass times D²/16. The four local fibers each carry A/4. A failed fiber carries no force. All four must fail to delete the beam.
- Set `solid_bc` and `beam_bc` using bitwise combinations of `FixX`, `FixY`, `FixZ` and, for beams, `FixRX`, `FixRY`, `FixRZ`. An empty solid mask inherits the mesh's bottom Y and X/Z locks. The Top flag alone leaves the surface free. A motion entry such as `m.beam_motion.push_back({3,1,{{0,0},{.02,-.004}}})` overrides the corresponding fixity. Axes 0–2 specify translations and 3–5 give integrated global angular rates in radians. Reference displacements start at zero. A nonzero initial nodal displacement is applied in the first drift.
- Curves use strictly increasing times, linear interpolation and constant extrapolation. A velocity-only plate curve is integrated to obtain its displacement. If both plate curves are given, displacement controls geometry and velocity controls relative rates. `damping_global` overrides `cfg.damping`. Gravity multiplies physical nodal mass. The reported physical and added masses cover the deformable domain. The prescribed plate has its own mass and Izz.
- With automatic stepping, each live element updates its CFL estimate every step. A negative `dt2ms` increases an element's retained mass ratio to at least `(|dt2ms| / dt_element)^2`. The automatic step is at least `cfg.tssfac * |dt2ms|` except when clipped to the end time. A positive `cfg.dt` explicitly selects a fixed step. Deleted elements retain nodal inertia.
- CBIS uses each unique end node plus `ncoup` equally spaced interior points per element (default 2). Half-segment tributaries at the endpoints share the physical beam mass without changing the mass matrix. A shared face uses the lowest containing EID. Deletion removes that host permanently. A shared beam node retains only surviving incident tributaries.
- Contact uses reference upward faces and their current positions. Erosion exposes underlying faces. Plate `nx,nz` count bottom sampling intervals. `plate.force` is the world resultant, `plate.normal_force` the scalar normal reaction and `plate.friction_force` the world tangential vector. The Coulomb bound applies to that vector. A tilted normal contributes to the total horizontal force. `theta_z` is in radians and `omega_z` is staggered at the half step.
- A material cut sums the Y resistances of the upper nodes of each intersected element with compression positive. A node exactly on the plane belongs to the lower side. The values include the solid's viscosity and hourglass resistance. Use interior cuts. An oblique element is treated as a discrete cut through its connectivity.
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
