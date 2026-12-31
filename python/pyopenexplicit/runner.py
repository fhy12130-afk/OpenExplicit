"""CLI discovery, structured preflight reports, solver jobs and parameter sweeps."""

import json
import os
import shutil
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

from ._doe import generate_cases


@dataclass(frozen=True)
class RunResult:
    deck_path: Path
    out_dir: Path
    summary: dict
    stdout: str
    stderr: str
    returncode: int


@dataclass(frozen=True)
class DoeRunResult:
    case_id: int
    parameters: dict
    result: RunResult

    @property
    def out_dir(self):
        return self.result.out_dir


def find_solver(explicit_path=None) -> Path:
    """Resolve a solver without changing PATH or the process working directory."""
    configured = explicit_path or os.environ.get("OPENEXPLICIT_BIN")
    if configured:
        local = Path(configured).expanduser()
        if local.is_file() and os.access(local, os.X_OK):
            return local.resolve()
        path = shutil.which(os.fspath(configured))
        if path is None:
            raise FileNotFoundError(f"Cannot execute OpenExplicit solver: {configured}")
        return Path(path).resolve()
    path = shutil.which("openexplicit")
    if path:
        return Path(path).resolve()
    name = "openexplicit.exe" if os.name == "nt" else "openexplicit"
    for root in (Path.cwd(), Path(__file__).resolve().parents[2]):
        for folder in sorted(root.glob("build*")):
            for subdir in ("", "Release", "Debug", "RelWithDebInfo"):
                candidate = folder / subdir / name
                if candidate.is_file() and os.access(candidate, os.X_OK):
                    return candidate.resolve()
    raise FileNotFoundError("OpenExplicit not found. Set OPENEXPLICIT_BIN or pass solver=...")


def _query(solver, *args):
    result = subprocess.run(
        [find_solver(solver), *args, "--json"],
        check=False,
        capture_output=True,
        encoding="utf-8",
        errors="replace",
    )
    if result.returncode != 2 or not result.stdout.strip():
        result.check_returncode()
    report = json.loads(result.stdout)
    if not report.get("unsupported_blockers"):
        result.check_returncode()
    return report


def detect_hardware(solver=None) -> dict:
    return _query(solver, "--detect-hardware")


def _config(gmsh_config):
    if gmsh_config is True:
        return ["--gmsh-config"]
    return ["--gmsh-config", gmsh_config] if gmsh_config else []


def check_deck(deck_path, gmsh_config=None, solver=None) -> dict:
    """Return the CLI report including any unsupported keyword blockers."""
    return _query(solver, "--check-deck", deck_path, *_config(gmsh_config))


def mesh_quality(deck_path, gmsh_config=None, export_initial_vtu=None, solver=None) -> dict:
    args = _config(gmsh_config)
    if export_initial_vtu is not None:
        args += ["--export-initial-vtu", export_initial_vtu]
    return _query(solver, "--mesh-quality", deck_path, *args)


def run_deck(
    deck_path,
    out_dir,
    backend="auto",
    prec="fp64",
    threads=None,
    subcycle=0,
    d3plot=False,
    binout=False,
    db=True,
    vtu=False,
    extra_args=None,
    on_event=None,
    solver=None,
) -> RunResult:
    """Run one deck. Relative output options are interpreted under out_dir."""
    deck = Path(deck_path).resolve(strict=True)
    out = Path(out_dir).resolve()
    args = [
        find_solver(solver),
        "--deck",
        deck,
        "--backend",
        backend,
        "--prec",
        prec,
        "--json",
        "summary.json",
    ]
    if threads is not None:
        args += ["--threads", str(threads)]
    if subcycle:
        args += ["--subcycle", str(subcycle)]
    if d3plot:
        args += ["--d3plot", "d3plot"]
    if binout:
        args += ["--binout", "binout0000"]
    if db:
        args += ["--db-dir", "."]
    if vtu:
        args += ["--vtu", "final.vtu"]
    if on_event is not None:
        args += ["--ipc-jsonl", "-"]
    if extra_args:
        if isinstance(extra_args, (str, bytes)):
            raise TypeError("extra_args must be a sequence of arguments")
        args.extend(map(str, extra_args))
    out.mkdir(parents=True, exist_ok=True)
    diagnostics = []
    # Spool stdout independently so a long summary cannot block the live stream.
    with tempfile.TemporaryFile() as output:
        with subprocess.Popen(
            args, cwd=out, stdout=output, stderr=subprocess.PIPE, encoding="utf-8", errors="replace"
        ) as proc:
            try:
                for line in proc.stderr:
                    if on_event is not None and line.startswith("{"):
                        try:
                            event = json.loads(line)
                        except json.JSONDecodeError:
                            pass
                        else:
                            if isinstance(event, dict) and "event" in event:
                                on_event(event)
                                continue
                    diagnostics.append(line)
                status = proc.wait()
            except BaseException:
                proc.kill()
                raise
        output.seek(0)
        stdout = output.read().decode("utf-8", "replace")
    stderr = "".join(diagnostics)
    if status:
        raise subprocess.CalledProcessError(status, args, stdout, stderr)
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    return RunResult(deck, out, summary, stdout, stderr, status)


def run_doe(
    deck_path, out_root, param_grid: dict[str, list], max_workers=1, **run_kwargs
) -> list[DoeRunResult]:
    """Run the Cartesian product in isolated directories and return grid order."""
    if not isinstance(max_workers, int) or max_workers < 1:
        raise ValueError("max_workers must be a positive integer")
    run_kwargs["solver"] = find_solver(run_kwargs.get("solver"))
    cases = generate_cases(Path(deck_path).resolve(strict=True), Path(out_root).resolve(), param_grid)

    def run(case):
        number, params, deck = case
        return DoeRunResult(number, params, run_deck(deck, deck.parent, **run_kwargs))

    with ThreadPoolExecutor(max_workers=max_workers) as pool:
        return list(pool.map(run, cases))
