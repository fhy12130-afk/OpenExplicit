"""Exercise the Linux dynamic CLI with isolated C fixtures, without CUDA or a GPU."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def verify(binary, work):
    root = Path(__file__).resolve().parents[1]
    cli = work / "openexplicit"
    shutil.copy2(binary, cli)
    plugin = work / "libopenexplicit_cuda.so"
    (work / "driver").mkdir()
    (work / "job").mkdir()
    driver = work / "driver/libcuda.so.1"
    cc = [os.getenv("CC", "cc"), "-std=c11", "-fPIC", "-shared", "-Wall", "-Wextra",
          "-Wpedantic", "-Werror", "-I", root / "src", root / "tests/m16_mock_cuda.c"]
    subprocess.run([*cc, "-o", plugin], check=True)
    env = os.environ.copy()
    env.pop("OPENEXPLICIT_CUDA_PLUGIN_PATH", None)
    env["LD_LIBRARY_PATH"] = str(driver.parent)

    def run(*args, code=0, **extra):
        p = subprocess.run([cli, *args], cwd=work / "job", env={**env, **extra},
                           text=True, capture_output=True, timeout=30)
        assert p.returncode == code, (args, p.returncode, p.stdout, p.stderr)
        return p

    def detect(**extra):
        return json.loads(run("--detect-hardware", "--json", **extra).stdout)

    # Mask even an installed driver. A plugin entry called before driver checks aborts.
    driver.write_bytes(b"not a loadable library")
    missing = detect(MOCK_FORBID_PLUGIN="1")
    assert not missing["cuda_driver_available"] and not missing["cuda_plugin_loaded"]
    subprocess.run([*cc, "-DMOCK_DRIVER", "-o", driver], check=True)
    failed = detect(MOCK_INIT_FAILURE="1", MOCK_FORBID_PLUGIN="1")
    assert failed["cuda_driver_available"] and not failed["cuda_available"]
    for override in [None, work, plugin]:
        h = detect(**({"OPENEXPLICIT_CUDA_PLUGIN_PATH": str(override)} if override else {}))
        assert h["cuda_available"] and h["cuda_plugin_loaded"]
        assert [d["name"] for d in h["gpus"]] == ["Plugin 0", "Plugin 1"]
        assert h["gpus"][1]["vram_free_mb"] == 4096
    for prec in ["fp32", "fp64"]:
        args = ["--backend", "gpu", "--steps", "1", "--prec", prec]
        assert "fixture bar" in run(*args, code=1).stderr
        assert "fixture structural" in run(*args, "--deck", root / "examples/m9_impact.k", code=1).stderr
    for bad in [{"MOCK_BAD_ABI": "1"}, {"MOCK_MISSING_SLOT": "1"},
                {"OPENEXPLICIT_CUDA_PLUGIN_PATH": str(work / "missing.so")},
                {"OPENEXPLICIT_CUDA_PLUGIN_PATH": str(driver)}]:
        h = detect(**bad)
        assert h["cuda_driver_available"] and not h["cuda_available"] and not h["cuda_plugin_loaded"]
        assert [d["name"] for d in h["gpus"]] == ["Driver 0", "Driver 1"]
        assert h["gpus"][1]["vram_total_mb"] == 9216
        run("--backend", "gpu", "--steps", "1", "--threads", "2", "--json", "run.json", **bad)
        result = json.loads((work / "job/run.json").read_text())
        assert result["backend"] == "cpu" and result["threads"] == 2


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="m16 loader ") as directory:
        verify(Path(sys.argv[1]).resolve(), Path(directory))
    print("M16 dynamic loader fixture passed")
