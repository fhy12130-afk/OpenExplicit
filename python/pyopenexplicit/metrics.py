"""Aligned history errors and portable machine-learning datasets."""

import csv
import math
from dataclasses import dataclass
from pathlib import Path

from ._binary import array, np
from .d3plot import D3Plot


@dataclass(frozen=True)
class CurveMetrics:
    peak_a: float
    peak_b: float
    peak_error_pct: float
    rmse: float
    nrmse_pct: float
    max_abs_error: float
    impulse_a: float
    impulse_b: float
    impulse_error_pct: float
    overlap_points: int


def _series(t, y):
    t, y = list(map(float, t)), list(map(float, y))
    if not t or len(t) != len(y):
        raise ValueError("Time and value arrays must have the same nonzero length")
    if not all(map(math.isfinite, t)) or not all(map(math.isfinite, y)):
        raise ValueError("Expected finite time and value samples")
    if any(a >= b for a, b in zip(t, t[1:])):
        raise ValueError("Sample times must increase strictly")
    return t, y


def compare_curves(t_a, y_a, t_b, y_b) -> CurveMetrics:
    """Compare on A's samples in the closed overlap, interpolating only B."""
    ta, ya = _series(t_a, y_a)
    tb, yb = _series(t_b, y_b)
    j = count = 0
    prev_t = prev_a = prev_b = 0.0
    peak_a = peak_b = squares = error = ia = ib = 0.0
    low, high = math.inf, -math.inf
    for t, a in zip(ta, ya):
        if t < tb[0] or t > tb[-1]:
            continue
        while j + 1 < len(tb) and tb[j + 1] <= t:
            j += 1
        b = yb[j]
        if tb[j] < t:
            b += (yb[j + 1] - b) * ((t - tb[j]) / (tb[j + 1] - tb[j]))
        if count:
            ia += 0.5 * (prev_a + a) * (t - prev_t)
            ib += 0.5 * (prev_b + b) * (t - prev_t)
        prev_t, prev_a, prev_b = t, a, b
        count += 1
        if abs(a) > abs(peak_a):
            peak_a = a
        if abs(b) > abs(peak_b):
            peak_b = b
        low, high = min(low, b), max(high, b)
        squares += (a - b) * (a - b)
        error = max(error, abs(a - b))
    if not count:
        raise ValueError("No samples of A in the overlap")
    rmse = math.sqrt(squares / count)
    metrics = CurveMetrics(
        peak_a,
        peak_b,
        100 * (abs(peak_a) - abs(peak_b)) / max(abs(peak_b), 1e-30),
        rmse,
        100 * rmse / max(high - low, abs(peak_b), 1e-30),
        error,
        ia,
        ib,
        100 * (ia - ib) / max(abs(ib), 1e-30),
        count,
    )
    if not all(map(math.isfinite, vars(metrics).values())):
        raise ValueError("Curve metric overflow")
    return metrics


def read_csv_history(path) -> dict:
    """Return column arrays, retaining labels (e.g. domain, side) as strings."""

    def column(values):
        try:
            return array([float(v) if v.strip() else math.nan for v in values])
        except ValueError:
            return array(values)

    with Path(path).open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream)
        names = [key.strip() for key in next(reader, [])]
        if not names or "" in names or len(set(names)) != len(names):
            raise ValueError("Expected unique nonempty CSV column names")
        columns = {name: [] for name in names}
        for row in reader:
            if not row:
                continue
            if len(row) != len(names):
                raise ValueError(f"Invalid column count on CSV line {reader.line_num}")
            for key, value in zip(names, row):
                columns[key].append(value)
    return {key: column(values) for key, values in columns.items()}


_GEOMETRY = (
    "word_size",
    "is_eigen",
    "node_ids",
    "solid_ids",
    "beam_ids",
    "shell_ids",
    "part_ids",
    "reference_coords",
    "solid_conn",
    "beam_conn",
    "shell_conn",
    "times",
)
_FIELDS = (
    "coords",
    "disp",
    "velocity",
    "acceleration",
    "solid_stress",
    "solid_epsp",
    "solid_alive",
    "temperature",
    "beam_values",
    "shell_values",
    "beam_alive",
    "shell_alive",
    "global_values",
)


def _dataset(path, target):
    plot = D3Plot(path)
    if not len(plot):
        raise ValueError("No states to export")
    output = Path(target)
    if output.exists() and any(output.samefile(volume) for volume in plot.volumes):
        raise ValueError("An export must not overwrite the plot family")
    return plot


def export_npz(d3plot_path, out_npz):
    """Write one compressed NumPy archive containing geometry and stacked states."""
    if np is None:
        raise ImportError("export_npz requires NumPy. Install pyopenexplicit[numpy].")
    plot = _dataset(d3plot_path, out_npz)
    data = {key: getattr(plot, key) for key in _GEOMETRY}
    for i in range(len(plot)):
        state = plot.read_state(i)
        for key in _FIELDS:
            values = getattr(state, key)
            if not i:
                data[key] = np.empty((len(plot), *values.shape), dtype=values.dtype)
            data[key][i] = values
    with Path(out_npz).open("wb") as output:
        np.savez_compressed(output, **data)


def export_hdf5(d3plot_path, out_h5):
    """Write an HDF5 dataset using memory bounded by one state."""
    try:
        import h5py
    except ImportError as error:
        raise ImportError("export_hdf5 requires h5py. Install pyopenexplicit[hdf5].") from error
    plot = _dataset(d3plot_path, out_h5)
    with h5py.File(out_h5, "w") as output:
        for key in _GEOMETRY:
            output[key] = getattr(plot, key)
        for i in range(len(plot)):
            state = plot.read_state(i)
            for key in _FIELDS:
                values = getattr(state, key)
                if not i:
                    output.create_dataset(key, shape=(len(plot), *values.shape), dtype=values.dtype)
                if values.size:
                    output[key][i] = values
