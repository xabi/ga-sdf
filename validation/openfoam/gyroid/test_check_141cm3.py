import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from check_141cm3 import (
    checks,
    compare_windows,
    field_values,
    metrics,
    pair_gap,
    periodic_patches,
    read_targets,
    snapshot,
)


class CellBalance(unittest.TestCase):
    def test_matched_periodic_faces(self):
        a = [(0.0, 0.0, 0.0), (0.01, 1.0, 0.0), (0.0, 1.0, 1.0), (0.0, 0.0, 1.0)]
        b = [(x + 1, y, z) for x, y, z in a]
        self.assertAlmostEqual(pair_gap([a], [[b[1], b[0], b[3], b[2]]], 0, 1.0), 0.0)
        self.assertGreater(pair_gap([a], [b], 0, 1.0), 0.0)
        b[0] = (1.01, 0.0, 0.0)
        self.assertAlmostEqual(pair_gap([a], [b[::-1]], 0, 1.0), 0.01)
        with self.assertRaises(ValueError):
            pair_gap([a], [], 0, 1.0)

    def setUp(self):
        self.target = t = read_targets()["laminar"]
        uz = t["flow_m3_s"] * t["pitch_m"]
        self.inputs = dict(
            volume=t["porosity"] * t["pitch_m"] ** 3,
            area=t["wet_m2"],
            int_uz=uz,
            int_uz_theta=uz * 0.02,
            wall_W=t["source_W"],
            acceleration=0.05,
        )

    def test_hot_water_at_one_thirtieth_flow(self):
        t = read_targets()
        self.assertAlmostEqual(t["hot"]["flow_m3_s"] / self.target["flow_m3_s"], 30)
        self.assertAlmostEqual(t["cold"]["Re"], 860.2813, places=4)
        r = metrics(self.target, **self.inputs)
        self.assertAlmostEqual(r["Re"], 81.1678, places=4)
        self.assertAlmostEqual(r["source_W"], 0.005551535227)
        self.assertAlmostEqual(r["theta_bulk_K"], 0.02)
        self.assertAlmostEqual(r["dp_cell_Pa"], 0.38872)
        self.assertAlmostEqual(r["h_W_m2K"], r["source_W"] / (self.inputs["area"] * 0.02))
        for key in ("flow_error", "area_error", "porosity_error", "balance_error"):
            self.assertAlmostEqual(r[key], 0.0)

    def test_independent_source_and_wall(self):
        self.inputs["wall_W"] *= 0.9
        r = metrics(self.target, **self.inputs)
        self.assertAlmostEqual(r["balance_error"], 0.1)
        self.assertAlmostEqual(r["h_W_m2K"], self.inputs["wall_W"] / (self.inputs["area"] * 0.02))
        r = metrics(self.target, **self.inputs, storage_W=0.1 * self.target["source_W"])
        self.assertAlmostEqual(r["balance_error"], 0.0)

    def test_invalid_flux_and_missing_values(self):
        for key in self.inputs:
            for value in (0.0, -1.0, math.inf, math.nan):
                with self.subTest(key=key, value=value), self.assertRaises(ValueError):
                    metrics(self.target, **{**self.inputs, key: value})

    def test_patch_signs_and_closure(self):
        r = metrics(self.target, **self.inputs)
        q = self.target["flow_m3_s"]
        self.assertEqual(checks(r, self.target, z_min=-q, z_max=q), [])
        self.assertEqual(checks(r, self.target, z_min=-q, z_max=1.002 * q), ["z_closure"])
        self.assertEqual(checks(r, self.target, z_min=q, z_max=-q), ["z_min_error", "z_max_error"])
        self.assertIn("z_closure", checks(r, self.target, z_min=math.nan, z_max=q))

    def test_rejects_bad_mesh_and_balance_even_at_correct_flow(self):
        data = dict(self.inputs)
        data["area"] *= 1.03
        data["volume"] *= 0.9
        data["wall_W"] *= 1.2
        q = self.target["flow_m3_s"]
        r = metrics(self.target, **data)
        failed = checks(r, self.target, z_min=-q, z_max=q, turbulent=True, y_plus_max=1.2)
        self.assertCountEqual(
            failed, ["area_error", "porosity_error", "balance_error", "y_plus_max"]
        )

    def test_equal_windows_preserve_velocity_weighting_and_flag_drift(self):
        q = self.target["flow_m3_s"]
        first = dict(self.inputs, z_min=-q, z_max=q, storage_W=0.0)
        second = dict(first, acceleration=0.07, int_uz_theta=2 * first["int_uz_theta"])
        r = compare_windows("laminar", first, second)
        self.assertAlmostEqual(r["theta_bulk_K"], 0.03)
        self.assertAlmostEqual(r["h_W_m2K"], first["wall_W"] / (0.03 * first["area"]))
        self.assertEqual(r["failed"], "dp_cell_Pa_drift|h_W_m2K_drift")

    def test_fields_with_return_flow(self):
        t = self.target
        vol = self.inputs["volume"] / 2
        q = t["flow_m3_s"]
        u = q * t["pitch_m"] / vol
        with TemporaryDirectory() as folder:
            path = Path(folder)
            mesh = path / "constant/polyMesh"
            mesh.mkdir(parents=True)
            boundary = "".join(
                f"{axis}{side} {{ type cyclicAMI; neighbourPatch {axis}{other}; }}\n"
                for axis in "xyz"
                for side, other in (("Min", "Max"), ("Max", "Min"))
            )
            (mesh / "boundary").write_text(boundary)
            with self.assertRaises(ValueError):
                periodic_patches(boundary.replace("type cyclicAMI", "type patch", 1))
            with self.assertRaises(ValueError):
                periodic_patches(boundary.replace("neighbourPatch xMax", "neighbourPatch zMax"))
            end = path / "800"
            end.mkdir()

            def write(name, values, kind="scalar"):
                (end / name).write_text(f"internalField nonuniform List<{kind}> 2\n({values});")

            write("V", f"{vol} {vol}")
            write("U", f"(0 0 {2 * u}) (0 0 {-u})", "vector")
            write("C", "(0 0 0.002) (0 0 -0.003)", "vector")
            write("T", "-0.013 -0.013")
            (end / "phi").write_text(
                f"zMin {{ value nonuniform List<scalar> 1 ({-q}); }}\n"
                f"zMax {{ value nonuniform List<scalar> 1 ({q}); }}"
            )
            (path / "log.solve").write_text(
                f"Time = 800\npressure gradient = 0.05\ntotal area = {t['wet_m2']}\n"
                f"areaNormalIntegrate(gyroidWall) of gradT = {t['source_W'] / t['k_W_mK']}\nEnd\n"
            )
            result = snapshot("laminar", path)
            self.assertEqual(result["failed"], "")
            self.assertEqual(result["drift"], "unassessed")
            self.assertAlmostEqual(result["theta_bulk_K"], 0.02)
            # The serial scalar solve appends a second block per time. Its wall
            # area must not be confused with the hydraulic z patch area.
            previous = path / "600"
            previous.mkdir()
            for name in ("U", "phi", "T"):
                (previous / name).write_bytes((end / name).read_bytes())
            steps = (600, 800)
            flow = "".join(
                f"Time = {i}\npressure gradient = 0.05\ntotal area = 1e-5\n" for i in steps
            )
            thermal = "".join(
                f"Time = {i}\nsurfaceFieldValue wallGradInt write:\n"
                f"total area = {t['wet_m2']}\n"
                f"areaNormalIntegrate(gyroidWall) of gradT = {t['source_W'] / t['k_W_mK']}\n"
                for i in steps
            )
            (path / "log.solve").write_text(flow + "End\n" + thermal + "End\n")
            pair = snapshot("laminar", path)
            self.assertEqual(pair["failed"], "")
            self.assertEqual(pair["drift"], "two_snapshots")
            self.assertEqual(pair["h_W_m2K_drift"], 0.0)
            self.assertEqual(pair["dp_cell_Pa_drift"], 0.0)
            (end / "T").unlink()
            flow = snapshot("laminar", path, flow_only=True)
            self.assertEqual(flow["scope"], "flow")
            self.assertEqual(flow["failed"], "")
            self.assertNotIn("h_W_m2K", flow)
            with self.assertRaises(FileNotFoundError):
                snapshot("laminar", path)
            with self.assertRaises(ValueError):
                field_values("internalField nonuniform List<scalar> 2 (0.1);")


if __name__ == "__main__":
    unittest.main()
