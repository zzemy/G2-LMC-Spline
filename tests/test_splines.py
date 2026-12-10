"""Unit tests for G2-LMC Spline solver and Cubic B-Spline baseline."""

import json
from pathlib import Path
import sys
import unittest
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.g2_lmc_spline import G2LMCSpline, eval_B_vw
from src.cubic_bspline import CubicInterpolatingBSpline


class TestSplines(unittest.TestCase):
    def test_quartic_blending_endpoint_derivatives(self):
        v, w = 0.23, 0.37
        b0, bp0, bpp0 = eval_B_vw(0.0, v, w)
        b1, bp1, bpp1 = eval_B_vw(1.0, v, w)
        self.assertAlmostEqual(b0, 1.0, places=12)
        self.assertAlmostEqual(bp0, 0.0, places=12)
        self.assertAlmostEqual(bpp0, -3.0 / (8.0 * v * v), places=12)
        self.assertAlmostEqual(b1, 0.0, places=12)
        self.assertAlmostEqual(bp1, 0.0, places=12)
        self.assertAlmostEqual(bpp1, 3.0 / (8.0 * w * w), places=12)

    def test_all_datasets_g2_and_interpolation(self):
        for jf in sorted((ROOT / "datasets").glob("*.json")):
            data = json.loads(jf.read_text(encoding="utf-8"))
            for case in data["cases"]:
                a_vals = case.get("a_params") or case["a_presets"]["uniform_default"]
                spl = G2LMCSpline(
                    case["points"],
                    a_params=a_vals,
                    closed=case["closed"],
                    virtual_points=case.get("virtual_points"),
                )
                sampled = spl.sample(80)
                joints = sampled["positions"][sampled["joint_indices"]]
                expected = np.asarray(case["points"], dtype=float)
                self.assertLess(float(np.max(np.linalg.norm(joints - expected, axis=1))), 1e-12)
                metrics = spl.compute_metrics(80)
                self.assertLess(metrics["max_ortho_err"], 1e-12)
                self.assertLess(metrics["max_g2_err"], 1e-10)
                self.assertEqual(int(metrics["extraneous_peaks"]), 0)

    def test_flat_point_zero_curvature(self):
        data = json.loads((ROOT / "datasets" / "03_s_curve_open.json").read_text(encoding="utf-8"))
        case = next(c for c in data["cases"] if c["name"] == "s_curve_with_flat_point")
        spl = G2LMCSpline(
            case["points"],
            a_params=case["a_params"],
            closed=False,
            virtual_points=case["virtual_points"],
        )
        _, _, _, k_flat = spl.segments[3].evaluate(0.0)
        self.assertAlmostEqual(k_flat, 0.0, places=12)

    def test_strict_local_support(self):
        data = json.loads((ROOT / "datasets" / "05_curvature_tuning_and_locality.json").read_text(encoding="utf-8"))
        base = data["cases"][0]
        pert = data["cases"][1]
        s_base = G2LMCSpline(base["points"], base["a_presets"]["uniform_default"], False, base["virtual_points"]).sample(80)
        s_pert = G2LMCSpline(pert["points"], pert["a_params"], False, pert["virtual_points"]).sample(80)
        for remote_idx in (0, 1, 8, 9):
            diff = float(np.max(np.linalg.norm(s_base["segment_positions"][remote_idx] - s_pert["segment_positions"][remote_idx], axis=1)))
            self.assertLess(diff, 1e-12)

    def test_cubic_bspline_interpolation(self):
        data = json.loads((ROOT / "datasets" / "01_octagon_closed.json").read_text(encoding="utf-8"))
        case = data["cases"][0]
        bsp = CubicInterpolatingBSpline(case["points"], closed=True, parameterization="centripetal")
        sampled = bsp.sample(80)
        joints = sampled["positions"][sampled["joint_indices"]]
        self.assertLess(float(np.max(np.linalg.norm(joints - np.asarray(case["points"]), axis=1))), 1e-12)
        metrics = bsp.compute_metrics(80)
        self.assertLess(metrics["max_g2_err"], 1e-10)


if __name__ == "__main__":
    unittest.main()
