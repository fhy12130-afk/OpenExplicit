"""Exercise the compiled solver, its actual native files and both optional export paths."""

import math
import struct
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
EXAMPLES = ROOT / "examples"
sys.path.insert(0, str(ROOT / "python"))

import pyopenexplicit as oe


def f32(x):
    return struct.unpack("<f", struct.pack("<f", x))[0]


class SolverTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(prefix="M20 sdk ")
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name)

    def test_preflight(self):
        self.assertEqual(oe.__version__, "2.6.0")
        self.assertEqual(oe.find_solver(oe.find_solver()), oe.find_solver())
        self.assertGreater(oe.detect_hardware()["cpu_cores"], 0)
        config = EXAMPLES / "m18_gmsh_beam_config.json"
        mesh = EXAMPLES / "m18_gmsh_beam_v4.msh"
        for deck, fmt, cfg in [
            (EXAMPLES / "m17_hex8.k", "lsdyna", None),
            (EXAMPLES / "m18_abaqus_cantilever.inp", "abaqus", None),
            (mesh, "gmsh", config),
        ]:
            report = oe.check_deck(deck, gmsh_config=cfg)
            self.assertEqual(report["deck_format"], fmt)
            self.assertEqual(report["raw_element_count"], 40)
            self.assertFalse(report["unsupported_blockers"])
        initial = self.tmp / "mesh.vtu"
        quality = oe.mesh_quality(mesh, config, initial)
        self.assertEqual(quality["total_elements"], 40)
        self.assertEqual(quality["inverted_count"], 0)
        self.assertEqual(quality["wave_speed_source"], "deck_materials")
        self.assertGreater(initial.stat().st_size, 100)
        blocked = self.tmp / "unsupported.k"
        blocked.write_text("*KEYWORD\n*FOO_UNSUPPORTED\n*END\n")
        self.assertTrue(oe.check_deck(blocked)["unsupported_blockers"])
        with self.assertRaises(subprocess.CalledProcessError):
            oe.run_deck(blocked, self.tmp / "blocked", backend="cpu")

    def impact(self, precision):
        events = []
        result = oe.run_deck(
            EXAMPLES / "m9_impact.k",
            self.tmp / precision,
            backend="cpu",
            threads=1,
            d3plot=True,
            binout=True,
            vtu=True,
            on_event=events.append,
            extra_args=["--plot-every", 50, "--sample-every", 50, "--d3plot-prec", precision],
        )
        self.assertEqual(result.returncode, 0)
        self.assertEqual(result.summary["backend"], "cpu")
        self.assertEqual([e["event"] for e in events], ["init"] + ["progress"] * 4 + ["done"])
        self.assertTrue((result.out_dir / "final.vtu").exists())
        return result.out_dir

    def test_d3plot_and_binout_exact_parity(self):
        for precision, word_size, rounded in [("sp", 4, f32), ("dp", 8, float)]:
            out = self.impact(precision)
            csv = oe.read_csv_history(out / "glstat.csv")
            plot = oe.D3Plot(out / "d3plot")
            self.assertEqual(plot.word_size, word_size)
            self.assertEqual(len(plot), 5)
            self.assertEqual(list(plot.times), list(map(rounded, csv["time_s"])))
            self.assertEqual(list(plot.solid_ids), [1, 2, 3, 40])
            self.assertEqual(list(plot.shell_ids), [50])
            self.assertEqual(list(plot.beam_ids), [60, 70, 80])
            self.assertEqual(list(plot.part_ids), [1, 2, 4, 5, 6, 7, 8])
            self.assertEqual(list(plot.solid_conn[3]), [2, 4, 6, 21, 21, 21, 21, 21, 3])
            self.assertEqual(list(plot.beam_conn[0]), [3, 7, 4, 0, 0, 5])
            self.assertEqual(list(plot.shell_conn[0]), [1, 2, 6, 5, 4])
            archive = oe.Binout(out / "binout0000")
            self.assertIn("elout/solid", archive.branches())
            self.assertIn("kinetic_energy", archive.variables("glstat"))
            self.assertEqual(archive.read("glstat", "metadata/version"), "OpenExplicit")
            self.assertEqual(list(archive.read("nodout", "ids")), [1, 5, 9])
            self.assertEqual(list(archive.read("glstat", "time")), list(map(f32, csv["time_s"])))
            for col, name in enumerate(("kinetic_energy", "internal_energy", "total_energy")):
                expected = csv[name + "_j"]
                self.assertEqual(list(archive.read("glstat", name)), list(map(f32, expected)))
                self.assertEqual(
                    [plot.read_state(i).global_values[col] for i in range(len(plot))],
                    list(map(rounded, expected)),
                )
            end = plot.read_state(-1)
            node = list(plot.node_ids).index(9)
            nodout = oe.read_csv_history(out / "nodout.csv")
            self.assertEqual(nodout["nid"][-1], 9)
            self.assertEqual(archive.read("nodout", "z_displacement")[-1][2], f32(nodout["uz_m"][-1]))
            self.assertEqual(end.velocity[node][2], rounded(nodout["vz_ms"][-1]))
            self.assertAlmostEqual(end.disp[node][2], nodout["uz_m"][-1], delta=2e-9)
            self.assertEqual(end.disp[node][2], end.coords[node][2] - plot.reference_coords[node][2])
            self.assertTrue(all(end.solid_alive))
            self.assertGreater(abs(end.solid_stress[0][2]), 1)
            self.assertEqual(list(end.solid_epsp), [0] * 4)
            self.assertEqual(len(end.temperature), 0)
            with self.assertRaises(IndexError):
                plot.read_state(5)

    def test_split_volumes_and_corruption(self):
        out = self.impact("sp")
        # Repack actual complete records into a root and two state volumes.
        base = out / "d3plot"
        h = oe.D3Plot(base).control
        stride = 4 * (1 + h[18] + h[16] * 9 + h[23] * 8 + h[28] * 7 + h[31] * 34)
        start = 4 * (64 + 3 * h[16] + 9 * h[23] + 6 * h[28] + 5 * h[31] + h[39])
        data = bytearray((out / "d3plot01").read_bytes())
        eof = struct.pack("<f", -999999.0)
        struct.pack_into("<f", data, 4 * (1 + h[18] + h[16] * 9), -999999.0)
        struct.pack_into("<8f", data, stride - 32, 1, 0, 2, 3, 0, 1, 0, 1)
        base.write_bytes(base.read_bytes()[:start] + data[:stride] + eof)
        (out / "d3plot01").write_bytes(data[stride : 3 * stride] + eof)
        (out / "d3plot02").write_bytes(data[3 * stride : 5 * stride] + eof)
        split = oe.D3Plot(base)
        self.assertEqual(len(split), 5)
        self.assertEqual(len(split.volumes), 3)
        self.assertEqual(split.read_state(0).solid_stress[0][0], -999999.0)
        self.assertEqual(list(split.read_state(0).solid_alive), [True, False, True, True])
        self.assertEqual(list(split.read_state(0).shell_alive), [False])
        self.assertEqual(list(split.read_state(0).beam_alive), [True, False, True])
        self.assertEqual(split.read_state(4).time, f32(2e-5))
        (out / "d3plot02").write_bytes(data[: stride - 4])
        with self.assertRaises(ValueError):
            oe.D3Plot(base)
        damaged = bytearray(base.read_bytes())
        struct.pack_into("<i", damaged, 4 * (64 + 3 * h[16]), h[16] + 1)
        base.write_bytes(damaged)
        with self.assertRaisesRegex(ValueError, "node index"):
            oe.D3Plot(base)
        archive = out / "binout0000"
        archive.write_bytes(archive.read_bytes()[:-4])
        with self.assertRaises(ValueError):
            oe.Binout(archive)

    def test_modal_eigout(self):
        out = oe.run_deck(EXAMPLES / "m12_modal.k", self.tmp, backend="cpu").out_dir
        modes = oe.D3Plot(out / "d3eigv")
        self.assertTrue(modes.is_eigen)
        self.assertEqual(modes.word_size, 8)
        self.assertEqual(len(modes), 10)
        self.assertEqual(
            list(modes.times), list(oe.read_csv_history(out / "eigout.csv")["frequency_hz"])
        )
        lines = (out / "eigout").read_text().splitlines()
        start = next(i for i, line in enumerate(lines) if "CYCLES" in line) + 1
        for i, freq in enumerate(modes.times):
            self.assertEqual(lines[start + i].split()[3], f"{freq:.6E}")
            self.assertGreater(max(math.hypot(*u) for u in modes.read_state(i).disp), 0.0)

    def test_thermal_and_subcycle(self):
        fire = oe.run_deck(
            EXAMPLES / "m15_fire_column.k",
            self.tmp / "fire",
            backend="cpu",
            d3plot=True,
            extra_args=["--steps", 2, "--d3plot-prec", "dp"],
        )
        plot = oe.D3Plot(fire.out_dir / "d3plot")
        temperatures = plot.read_state(-1).temperature
        self.assertEqual(len(temperatures), len(plot.node_ids))
        self.assertEqual(
            max(temperatures), oe.read_csv_history(fire.out_dir / "thout.csv")["max_temperature_k"][-1]
        )
        graded = oe.run_deck(
            EXAMPLES / "m19_graded_subcycle.k", self.tmp / "graded", backend="cpu", subcycle=8, db=False
        )
        self.assertEqual(graded.summary["subcycling"]["max_ratio"], 8)
        self.assertFalse((graded.out_dir / "glstat.csv").exists())

    def test_sweep_preserves_includes_and_order(self):
        source = self.tmp / "spring.k"
        text = "*KEYWORD\n*PARAMETER_LOCAL\nRk1,1e6,Itest,4\n*INCLUDE\nsdof.inc\n*END\n"
        source.write_text(text)
        inc = (EXAMPLES / "m7_sdof.k").read_text().replace("*KEYWORD", "").replace("*END", "")
        (self.tmp / "sdof.inc").write_text(inc.replace("1,1e6", "1,&k1"))
        values = [1e5, 1e6, 1e7]
        cases = oe.run_doe(
            source,
            self.tmp / "sweep",
            {"k1": values},
            max_workers=2,
            backend="cpu",
            extra_args=["--steps", 100],
        )
        self.assertEqual([case.parameters["k1"] for case in cases], values)
        self.assertEqual([case.case_id for case in cases], [1, 2, 3])
        self.assertEqual(source.read_text(), text)
        kinetic = [oe.read_csv_history(c.out_dir / "glstat.csv")["kinetic_energy_j"][-1] for c in cases]
        self.assertGreater(kinetic[0], kinetic[1])
        self.assertGreater(kinetic[1], kinetic[2])
        for grid in (
            {"bad": [1]},
            {"test": [1.5]},
            {"test": [2**53 + 1]},
            {"k1": [math.inf]},
            {"k1": range(101)},
        ):
            with self.assertRaises(ValueError):
                oe.run_doe(source, self.tmp / "invalid", grid)
        self.assertFalse((self.tmp / "invalid").exists())
        with self.assertRaises(FileExistsError):
            oe.run_doe(source, self.tmp / "sweep", {"k1": values})
        fixed = self.tmp / "fixed.k"
        fields = f"{'Rk1':<10}{'1e6':>10}{'Itest':<10}{4:>10}"
        fixed.write_text(text.replace("Rk1,1e6,Itest,4", fields))
        (result,) = oe.run_doe(
            fixed,
            self.tmp / "fixed",
            {"K1": [1e6], "test": [12]},
            backend="cpu",
            extra_args=["--steps", 100],
        )
        self.assertEqual(
            oe.read_csv_history(result.out_dir / "glstat.csv")["kinetic_energy_j"][-1], kinetic[1]
        )

    def test_abaqus_sweep(self):
        source = self.tmp / "beam.inp"
        source.write_text(
            '*Parameter\nload=-2000,modulus=2e11\n*Include,\n** note\n input="beam, 1.inc"\n'
        )
        data = (EXAMPLES / "m18_abaqus_cantilever.inp").read_text()
        (self.tmp / "beam, 1.inc").write_text(
            data.replace("-2000.", "<load>").replace("2.e11", "<modulus>")
        )
        runs = oe.run_doe(
            source, self.tmp / "abaqus", {"load": [-1000, -2000], "modulus": [1e11, 2e11]}, backend="cpu"
        )
        self.assertEqual(
            [tuple(r.parameters.values()) for r in runs],
            [(-1000, 1e11), (-1000, 2e11), (-2000, 1e11), (-2000, 2e11)],
        )

    def test_dataset(self):
        out = self.impact("dp")
        path = out / "d3plot"
        try:
            import numpy as np
        except ImportError:
            with self.assertRaisesRegex(ImportError, "NumPy"):
                oe.export_npz(path, out / "data.npz")
        else:
            with self.assertRaisesRegex(ValueError, "overwrite"):
                oe.export_npz(path, out / "d3plot01")
            oe.export_npz(path, out / "data.npz")
            with np.load(out / "data.npz", allow_pickle=False) as dataset:
                self.assertFalse(dataset["is_eigen"])
                self.assertEqual(dataset["word_size"], 8)
                self.assertEqual(dataset["coords"].shape, (5, 21, 3))
                self.assertEqual(dataset["temperature"].shape, (5, 0))
                np.testing.assert_array_equal(
                    dataset["disp"], dataset["coords"] - dataset["reference_coords"]
                )
        try:
            import h5py
        except ImportError:
            with self.assertRaisesRegex(ImportError, "h5py"):
                oe.export_hdf5(path, out / "data.h5")
        else:
            oe.export_hdf5(path, out / "data.h5")
            with h5py.File(out / "data.h5") as h5, np.load(out / "data.npz") as archive:
                self.assertEqual(set(h5), set(archive.files))
                for key in archive.files:
                    np.testing.assert_array_equal(h5[key][...], archive[key])


class CurveTests(unittest.TestCase):
    def test_analytical(self):
        # Same vectors and exact expectations as desktop/tests/compare.test.mjs.
        metric = oe.compare_curves([-1, 0, 1, 3, 4], [100, 0, 3, 7, -100], [0, 3], [0, 6])
        self.assertEqual(
            metric,
            oe.CurveMetrics(
                7, 6, 100 / 6, math.sqrt(2 / 3), 100 * math.sqrt(2 / 3) / 6, 1, 11.5, 9, 250 / 9, 3
            ),
        )
        signed = oe.compare_curves([0, 1, 2], [-3, -1, 3], [0, 1, 2], [-2, -2, 2])
        self.assertEqual(signed, oe.CurveMetrics(-3, -2, 50, 1, 25, 1, -1, -2, 50, 3))
        self.assertEqual(oe.compare_curves([0, 1], [2, 1], [1, 2], [0, 0]).nrmse_pct, 100 / 1e-30)

    def test_validation(self):
        for t, y in [
            ([], []),
            ([0], []),
            ([0, 0], [1, 2]),
            ([1, 0], [1, 2]),
            ([0], [math.nan]),
            ([math.inf], [2]),
            ([8], [2]),
            ([0], [1e300]),
        ]:
            with self.assertRaises(ValueError):
                oe.compare_curves(t, y, [0, 1], [0, 1])


if __name__ == "__main__":
    unittest.main(verbosity=2)
