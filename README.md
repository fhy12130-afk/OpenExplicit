# FHY-GPUFEM M2

Explicit updated-Lagrangian Hex8 in SI units. The CPU and CUDA time loops
share the element law, the node equations and the double-precision clock.
Both backends support FP32 and FP64, linear elasticity (default), mixed
hardening J2 plasticity and binary restart.

## Build and test

On dell-4080 run `check.cmd` from the repository root. It selects MSVC
14.38, NVCC 12.1 and SM 89. With CUDA available, CTest runs the original
smoke test and all three physics tests with GPU comparisons. CPU builds
run `test_hex8_unit`, `test_m1_bar_5k` and `test_m2_j2_restart`.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j4
ctest --test-dir build --output-on-failure -V
```

CMake 3.24+ probes for CUDA. Use `-DFHY_ENABLE_CUDA=OFF` to force a CPU
build. Use a fresh build directory when changing toolchains.

## Run

```sh
build/fhy_gpufem_bench --mesh s --csv history.csv --json final.json
build/fhy_gpufem_bench --mesh l --backend gpu --prec fp32 --assembly gather --steps 1000
build/fhy_gpufem_bench --mesh custom --nx 4 --ny 20 --nz 4 --dt 1e-6 --tend 0.020
python3 tools/gen_m1_lsdyna_deck.py --mesh s --out dyna_s
```

The bar measures 0.20 x 1.00 x 0.20 m in x,y,z order. Mesh-S has
10 x 50 x 10 cells and Mesh-L has 50 x 250 x 50. Y is axial. The
bottom has uy fixed, with ux fixed along x=0 and uz along z=0 on that
face. Only uy is prescribed at the top, reaching -1 mm in 20 ms by default. For
odd custom resolutions the lower of the two nearest grid lines is used
for each missing centerline or midpoint.

- Positive `--steps` overrides `--tend`. Otherwise the final step is
  clipped to the requested time. Set `--ramp` independently.
- With `--dt 0`, the initial and updated steps use TSSFAC times the
  minimum of V/(Amax*cp). Amax uses the largest oriented face area
  magnitude. `--cfl-every K` holds the step for K cycles between updates.
- CSV and JSON use SI units. Compression reactions are positive. With
  resistance f in M*a = load - f, bottom and top report sum(fy) and
  -sum(fy), respectively. The width change is ux(right)-ux(left) at
  mid-height and z=0. KE uses the most recent half-step velocity.
- The FP64 mesh origin holds `--y-offset`. Each element adds differences
  of reference coordinates and differences of displacements. The solver
  never forms global deformed coordinates to obtain an edge vector.
- Gather stores corner forces by local index and sums them in CSR order.
  Atomic scatters to nodes directly, so CUDA roundoff can vary by run.
  The CPU uses serial scatter for the latter option.
- Loop time excludes diagnostic reductions and transfers. GPU timing uses
  CUDA events between outputs. Wall time starts with a generated mesh and
  includes checkpoint I/O, solver allocations, initialization, uploads,
  marching and result retrieval. Device bytes count explicit solver
  allocations. Mesh generation, CSV and JSON formatting are outside both timers.

## Plasticity and loading

`--material j2` selects the rate-independent mixed-hardening law. Use
`--sigy` for the initial yield stress (20 MPa), `--etan` for the uniaxial
tangent (3 GPa) and `--beta` for the isotropic fraction (0.5). With
`H = E*Et/(E-Et)`, `beta*H` expands the yield radius and `(1-beta)*H` translates
its center. The return uses the relative deviatoric trial stress. Both
stress and backstress follow the Jaumann rate. Pure spin uses its finite
rotation solution to avoid drift at yield. Elastic kernels have no plastic
history loads, stores or field allocations.

`--delta` and `--ramp` set the stroke and duration. The monotonic quintic
goes from zero to -delta. The cyclic profile uses three equal quintic
segments ending at -delta, +delta and -delta. Both hold the final value.
Sampled `max_epsp` and `mean_epsp` are the maximum and arithmetic mean over
all elements. Both are zero in elastic runs.

```sh
build/fhy_gpufem_bench --material j2 --delta 0.002 --tend 0.010 --save-ckpt half.bin
build/fhy_gpufem_bench --material j2 --delta 0.002 --load-ckpt half.bin --tend 0.020 --sample-every 1 --csv resumed.csv --json resumed.json
build/fhy_gpufem_bench --material j2 --profile cyclic --beta 0 --delta 0.002 --csv cycle.csv
python3 tools/gen_m2_lsdyna_deck.py --out dyna_m2 --sigy 2e7 --etan 3e9 --beta 0.5 --delta 0.002 --tend 0.020
```

The Mesh-S small-strain reference at 2 mm compression is -24 MPa,
960 kN, 0.152 mm expansion and 0.0012 equivalent plastic strain.
The M2 R12 deck uses MAT_003 with rate effects disabled and requests
D3PLOT for the plastic strain field. Its 20 ms ramp is independent of
the termination time.

## Checkpoints

For the C++ API pass optional initial and final `Checkpoint<T>` pointers
after the config in `solve_cpu` or `solve_gpu`. Use `save_checkpoint(path,state)`
and `load_checkpoint(path,mesh,config)` for disk I/O. Repeat the
same mesh, precision, material, loads and integration options. Both
`--steps` and `--tend` are cumulative targets. The sampling interval
starts afresh at restart. Throughput uses only `executed_steps`.

- FHYCKPT1 v1 is little-endian. The header contains the precision, model,
  assembly, mesh sizes, a connectivity and boundary hash, and a separate
  input hash. A 64-bit FNV-1a footer covers the header and payload.
- The step clock and CFL countdown accompany u, v, stress, hourglass modes,
  energies and any plastic history. The previous resistance includes
  transient bulk viscosity. Gather stores all corner forces and Atomic
  stores assembled nodal forces. Changing assembly converts this first kick.
- For bitwise comparison use the same backend, precision, Gather mode and
  time grid. J2 time-controlled runs land at half the ramp duration even
  without a checkpoint. This can shorten a fixed step. With a fixed dt and
  a step-count target the grid stays uniform. For arbitrary other splits,
  use a cumulative step count on the same grid. Clipping a step to a new
  end time changes the integration path. CUDA Atomic sums may vary in order.

## LS-DYNA comparison

Both scripts write `main.k` with the same numbering (one-based), material,
sets, hourglass coefficient and analytical quintic ramp as their solver cases.
In M1, positive `--steps` sets ENDCYC. Use NODFOR for the two end resultants, NODOUT for
the seven displacement probes, SPCFORC for the supports and GLSTAT for
energies. Compare at matching physical times since automatic time steps
can differ.

The requested comparison deck uses ELFORM=1 and IHQ=4. The local solver
integrates the volume gradients exactly on bilinear faces. The [R12 manual,
*HOURGLASS](https://lsdyna.ansys.com/wp-content/uploads/2025/02/LS-DYNA_Manual_Volume_I_R12.pdf#page=2475)
lists the exact-volume stiffness option separately as IHQ=5. Check
distorted-cell behavior independently before assuming equivalence.
