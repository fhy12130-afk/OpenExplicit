"""OpenExplicit solver automation and native scientific data readers."""

from .binout import Binout
from .d3plot import D3Plot, D3PlotState
from .metrics import CurveMetrics, compare_curves, export_hdf5, export_npz, read_csv_history
from .runner import (
    DoeRunResult,
    RunResult,
    check_deck,
    detect_hardware,
    find_solver,
    mesh_quality,
    run_deck,
    run_doe,
)

__version__ = "3.0.0"
__all__ = [
    "Binout",
    "CurveMetrics",
    "D3Plot",
    "D3PlotState",
    "DoeRunResult",
    "RunResult",
    "check_deck",
    "compare_curves",
    "detect_hardware",
    "export_hdf5",
    "export_npz",
    "find_solver",
    "mesh_quality",
    "read_csv_history",
    "run_deck",
    "run_doe",
]
