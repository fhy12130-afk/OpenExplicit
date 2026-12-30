# FHY-GPUFEM M1

Explicit updated-Lagrangian Hex8 in SI units. The CPU and CUDA time loops
share the element law, the node equations and the double-precision clock.
Both backends support FP32 and FP64.

## Build and test

On dell-4080 run `check.cmd` from the repository root. It selects MSVC
14.38, NVCC 12.1 and SM 89. With CUDA available, CTest runs the original
smoke test and both physics tests with GPU comparisons.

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
face. Only uy is prescribed at the top, reaching -1 mm in 20 ms. For
odd custom resolutions the lower of the two nearest grid lines is used
for each missing centerline or midpoint.

- Positive `--steps` overrides `--tend`. The ramp duration remains 20 ms.
  Otherwise the final step is clipped to the requested time.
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
  includes solver allocations, initialization, uploads, marching and result
  retrieval. Device bytes count explicit solver allocations. Mesh generation,
  CSV and JSON formatting are outside both timers.

## LS-DYNA comparison

The script writes `main.k` with the same numbering (one-based), material,
sets, hourglass coefficient and analytical quintic ramp. Positive
`--steps` sets ENDCYC. Use NODFOR for the two end resultants, NODOUT for
the seven displacement probes, SPCFORC for the supports and GLSTAT for
energies. Compare at matching physical times since automatic time steps
can differ.

The requested comparison deck uses ELFORM=1 and IHQ=4. The local solver
integrates the volume gradients exactly on bilinear faces. The [R12 manual,
*HOURGLASS](https://lsdyna.ansys.com/wp-content/uploads/2025/02/LS-DYNA_Manual_Volume_I_R12.pdf#page=2475)
lists the exact-volume stiffness option separately as IHQ=5. Check
distorted-cell behavior independently before assuming equivalence.
