# pyopenexplicit 2.8.0

Use the OpenExplicit CLI from Python 3.9+ or read existing results without the solver. The core package uses only the standard library. Install from the repository root with `python -m pip install ./python`. For an uninstalled checkout, add `python/` to `PYTHONPATH`.

## Run and inspect an impact case

`find_solver()` checks a caller-supplied executable, `OPENEXPLICIT_BIN`, `PATH`, then local `build*` directories including multi-configuration builds. A configured executable must exist and be executable. The SDK passes arguments directly to the CLI.

```python
from pathlib import Path
import pyopenexplicit as oe

deck = Path("examples/m9_impact.k")
print(oe.detect_hardware()["cpu_cores"])
report = oe.check_deck(deck)
if report["unsupported_blockers"]:
    raise ValueError(report["unsupported_blockers"])
print(oe.mesh_quality(deck, export_initial_vtu="initial.vtu")["inverted_count"])

job = oe.run_deck(
    deck,
    "impact",
    backend="cpu",
    prec="fp64",
    threads=1,
    d3plot=True,
    binout=True,
    db=True,
    vtu=True,
    extra_args=["--d3plot-prec", "dp", "--plot-every", 50, "--sample-every", 50],
    on_event=lambda event: print(event["event"], event["pct"]),
)
print(job.summary["backend"], job.out_dir)
plot = oe.D3Plot(job.out_dir / "d3plot")
last = plot.read_state(-1)
print(len(plot), last.time, last.disp[0], last.solid_stress[0])
archive = oe.Binout(job.out_dir / "binout0000")
print(archive.branches(), archive.variables("glstat"))
print(archive.read("glstat", "kinetic_energy")[-1])
print(archive.read("nodout", "metadata/ids"))
```

`check_deck` and `mesh_quality` accept LS-DYNA, Abaqus and Gmsh files. For Gmsh use `gmsh_config=path` or `True` for the adjacent `<stem>.oe.json`. For a Gmsh solve use `extra_args=["--gmsh-config", Path(config).resolve()]`. Both preflight calls preserve structured unsupported-keyword reports, including CLI status 2.

`run_deck` defaults to `backend="auto"`, `prec="fp64"`, `threads=None`, `subcycle=0` and CSV databases enabled. The child runs in the output directory. Relative paths in `extra_args` resolve there. A successful `RunResult` has `deck_path`, `out_dir`, `summary` (from `summary.json`), `stdout`, `stderr` and `returncode`. Failures raise `subprocess.CalledProcessError`, whose `stderr` contains solver diagnostics. The optional callback receives decoded live JSONL records.

## Read native databases

Point `D3Plot` at the family root. The reader indexes SP or DP frames in that file and consecutive numbered volumes, with random access via `read_state(index)`. Negative indices count from the end. It supports the unpacked little-endian 3D structural layout handled by `src/io/d3plot_reader.hpp`. A state retains **true 1×** `coords` and `disp = coords - reference_coords`. The data are never magnified or color-clipped. For `d3eigv` the same fields carry normalized shapes, and `times` carries the modal frequencies in Hz or buckling factors.

| Field | Meaning |
| --- | --- |
| `node_ids`, `solid_ids`, `beam_ids`, `shell_ids`, `part_ids` | External identifiers in file order |
| `solid_conn`, `beam_conn`, `shell_conn` | One-based file indices with 9, 6, 5 columns. The final column indexes `part_ids`. Beam columns 1–2 give the endpoints, followed by the guide and reserved slots. |
| `velocity`, `acceleration`, `temperature` | Per-node fields, empty if absent |
| `solid_stress`, `solid_epsp` | Six stresses in xx, yy, zz, xy, yz, zx order and slot 6, which can hold plastic strain or material damage |
| `solid_alive`, `shell_alive`, `beam_alive` | Boolean masks, with topology and eroded entries retained |
| `global_values`, `beam_values`, `shell_values` | Global quantities and per-element records in native field order |

For a zero-based graph, take the node columns and subtract one. Account for repeated corners on tetrahedra and wedges. `Binout` follows the R12 LSDA symbol-table chain of one file. Read a branch's own `time` history alongside its variables. Scalar histories have one value per sample, vector histories have one row per sample, and ragged histories retain variable-length rows. Paths such as `elout/solid`, `metadata/ids` and `d000001/time` are supported. LSDA real fields often have SP precision even after an FP64 solve.

## Compare histories

```python
csv = oe.read_csv_history(job.out_dir / "glstat.csv")
stats = oe.compare_curves(
    csv["time_s"],
    csv["kinetic_energy_j"],
    archive.read("glstat", "time"),
    archive.read("glstat", "kinetic_energy"),
)
print(stats.overlap_points, stats.rmse, stats.nrmse_pct, stats.impulse_error_pct)
```

CSV columns are returned by name. Select a single entity and use matching units before comparing. Times must be strictly increasing and values finite. Desktop and Python both interpolate B onto A's samples in the closed overlap. The first signed peak of greatest magnitude wins ties. Peak error compares magnitudes. NRMSE uses the larger of B's range and peak magnitude. Impulse error uses the signed difference of trapezoidal integrals divided by the magnitude of B's integral. Percentage denominators have a floor of 1e-30. One common sample has zero impulse. Missing overlap raises `ValueError`.

## Sweep a parameter

```python
source = Path("examples/m7_sdof.k").read_text()
parametric = source.replace("*KEYWORD", "*KEYWORD\n*PARAMETER\nRk1,1e6", 1)
Path("spring.k").write_text(parametric.replace("1,1e6\n*MAT_DAMPER", "1,&k1\n*MAT_DAMPER"))
runs = oe.run_doe(
    "spring.k",
    "sweep",
    {"k1": [1e5, 1e6, 1e7]},
    max_workers=2,
    backend="cpu",
    extra_args=["--steps", 100],
)
for case in runs:
    print(case.case_id, case.parameters, case.result.summary["backend"], case.out_dir)
```

`run_doe` substitutes root-deck `*PARAMETER` / `*PARAMETER_LOCAL` entries, preserves source files and rebases includes. LS-DYNA supports comma pairs and fixed 10+10 fields. Abaqus supports `name=value` entries and `*Include, input=...` headers, including keyword continuations. Names are case-insensitive. Use the bare name without the LS-DYNA type prefix. A sweep accepts up to 100 Cartesian combinations and requires fresh `case_001`, `case_002`, … directories. Results preserve grid order even with parallel workers. Callbacks can run on worker threads.

## Export training data

With NumPy installed, numeric readers return arrays automatically. Install `python -m pip install './python[numpy]'` for NPZ or `python -m pip install './python[hdf5]'` for both formats. A missing optional package raises `ImportError` when its exporter is called.

```python
oe.export_npz(job.out_dir / "d3plot", "impact.npz")
oe.export_hdf5(job.out_dir / "d3plot", "impact.h5")
```

Both files expose the same named arrays. Geometry is stored once, `times` indexes the first axis of every state field, and absent fields have a zero-length dimension. Check the `is_eigen` flag before treating a dataset as a physical time series. `word_size` records the original precision. NPZ assembles all states in memory. HDF5 writes one frame at a time.

Run `python python/tests/test_pyopenexplicit.py` with `OPENEXPLICIT_BIN` set to the compiled executable, or use `ctest --test-dir build_m20 -R test_m20_pyopenexplicit --output-on-failure`.
