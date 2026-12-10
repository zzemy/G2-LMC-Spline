"""
Benchmark & comparison experiments (Task 4):
Compare G2-LMC Spline against ordinary C2 Cubic B-Spline interpolation across
all 5 datasets, output quantitative summaries (JSON/CSV), and generate 5 figures.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path
import sys
from typing import Any, Dict, List
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from src.g2_lmc_spline import G2LMCSpline
from src.cubic_bspline import CubicInterpolatingBSpline
from src.visualize import plot_curve_and_curvature


plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "figure.facecolor": "white",
})


def load_case(dataset_name: str, case_name: str) -> Dict[str, Any]:
    data = json.loads((ROOT / "datasets" / dataset_name).read_text(encoding="utf-8"))
    for c in data["cases"]:
        if c["name"] == case_name:
            return c
    raise KeyError(f"{case_name} not found in {dataset_name}")


def run_quantitative_benchmark(results_dir: Path) -> List[Dict[str, Any]]:
    """Run G2-LMC vs Cubic B-Spline (Centripetal & Chord) on all dataset cases."""
    rows: List[Dict[str, Any]] = []
    ds_files = sorted((ROOT / "datasets").glob("*.json"))

    for jf in ds_files:
        data = json.loads(jf.read_text(encoding="utf-8"))
        for case in data["cases"]:
            cname = case["name"]
            pts = case["points"]
            closed = case["closed"]
            vp = case.get("virtual_points")

            if "a_presets" in case:
                a_runs = list(case["a_presets"].items())
            else:
                a_runs = [("default", case["a_params"])]

            for preset_name, a_vals in a_runs:
                lmc = G2LMCSpline(pts, a_params=a_vals, closed=closed, virtual_points=vp)
                m_lmc = lmc.compute_metrics(120)
                rows.append({
                    "dataset": jf.name,
                    "case": cname,
                    "preset": preset_name,
                    "method": "G2-LMC Spline",
                    "max_g2_err": m_lmc["max_g2_err"],
                    "extraneous_peaks": int(m_lmc["extraneous_peaks"]),
                    "mean_peak_align_err": m_lmc["mean_peak_align_err"],
                    "max_peak_align_err": m_lmc["max_peak_align_err"],
                    "max_abs_curvature": m_lmc["max_abs_curvature"],
                })

            for param in ("centripetal", "chord"):
                bsp = CubicInterpolatingBSpline(pts, closed=closed, parameterization=param)
                m_bsp = bsp.compute_metrics(120)
                rows.append({
                    "dataset": jf.name,
                    "case": cname,
                    "preset": "-",
                    "method": f"Cubic B-Spline ({param})",
                    "max_g2_err": m_bsp["max_g2_err"],
                    "extraneous_peaks": int(m_bsp["extraneous_peaks"]),
                    "mean_peak_align_err": m_bsp["mean_peak_align_err"],
                    "max_peak_align_err": m_bsp["max_peak_align_err"],
                    "max_abs_curvature": m_bsp["max_abs_curvature"],
                })

    results_dir.mkdir(parents=True, exist_ok=True)
    (results_dir / "benchmark_summary.json").write_text(
        json.dumps(rows, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    with (results_dir / "benchmark_summary.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    return rows


def run_locality_benchmark(results_dir: Path) -> Dict[str, List[float]]:
    """Measure per-segment max displacement when perturbing center point p_5."""
    base_case = load_case("05_curvature_tuning_and_locality.json", "base_arch_11v_open")
    pert_case = load_case("05_curvature_tuning_and_locality.json", "perturbed_p5_arch_11v_open")

    a_base = base_case["a_presets"]["uniform_default"]
    lmc_base = G2LMCSpline(base_case["points"], a_params=a_base, closed=False, virtual_points=base_case["virtual_points"]).sample(120)
    lmc_pert = G2LMCSpline(pert_case["points"], a_params=pert_case["a_params"], closed=False, virtual_points=pert_case["virtual_points"]).sample(120)

    bsp_base = CubicInterpolatingBSpline(base_case["points"], closed=False, parameterization="centripetal").sample(120)
    bsp_pert = CubicInterpolatingBSpline(pert_case["points"], closed=False, parameterization="centripetal").sample(120)

    lmc_diffs = [
        float(np.max(np.linalg.norm(lmc_base["segment_positions"][i] - lmc_pert["segment_positions"][i], axis=1)))
        for i in range(len(lmc_base["segment_positions"]))
    ]
    bsp_diffs = [
        float(np.max(np.linalg.norm(bsp_base["segment_positions"][i] - bsp_pert["segment_positions"][i], axis=1)))
        for i in range(len(bsp_base["segment_positions"]))
    ]
    summary = {"g2_lmc_segment_diffs": lmc_diffs, "cubic_bspline_segment_diffs": bsp_diffs}
    (results_dir / "locality_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def generate_figures(results_dir: Path, locality: Dict[str, List[float]]) -> None:
    """Generate 5 high-resolution comparison figures in results/."""
    # Figure 1: Geometry + curvature comb on Regular Octagon and 4-Star
    oct_case = load_case("01_octagon_closed.json", "regular_octagon")
    star_case = load_case("02_star_closed.json", "star_4_pointed_8v")
    fig, axes = plt.subplots(2, 2, figsize=(11.0, 9.2), dpi=220)

    for col, (title, case) in enumerate([("Regular Octagon (8 pts)", oct_case), ("4-Pointed Star (8 pts)", star_case)]):
        lmc = G2LMCSpline(case["points"], a_params=case["a_params"], closed=True).sample(120)
        bsp = CubicInterpolatingBSpline(case["points"], closed=True, parameterization="centripetal").sample(120)
        bbox = float(np.max(np.ptp(lmc["positions"], axis=0)))
        max_k = max(float(np.max(np.abs(lmc["curvatures"]))), float(np.max(np.abs(bsp["curvatures"]))))
        comb_scale = 0.14 * bbox / max(max_k, 1e-6)

        ax_top = axes[0, col]
        ax_bot = axes[1, col]
        plot_curve_and_curvature(ax_top, ax_bot, lmc, case["points"], True, "G2-LMC Spline", "#1f4e79", "-", comb_scale, True)
        plot_curve_and_curvature(ax_top, ax_bot, bsp, case["points"], True, "Cubic B-Spline (Centripetal)", "#d95f02", "--", comb_scale, False)
        ax_top.set_aspect("equal", adjustable="datalim")
        ax_top.set_title(f"{title} — Geometry & Curvature Comb")
        ax_top.grid(True, ls="--", alpha=0.3)
        ax_top.legend(loc="best")

        ax_bot.set_title(f"{title} — |κ(s)| Curvature Profile")
        ax_bot.set_xlabel("Normalized Arc Length s / L")
        ax_bot.set_ylabel("|κ(s)|")
        if col == 1:
            ax_bot.set_yscale("symlog", linthresh=1.0)
            ax_bot.set_ylim(bottom=0.0)
        ax_bot.grid(True, ls="--", alpha=0.3)
        ax_bot.legend(loc="best")

    fig.tight_layout()
    fig.savefig(results_dir / "fig1_geometry_and_comb.png", dpi=220, bbox_inches="tight")
    plt.close(fig)

    # Figure 2: 5-Pointed Star detailed curvature comparison (Centripetal & Chord vs G2-LMC)
    star5 = load_case("02_star_closed.json", "star_5_pointed_10v")
    lmc5 = G2LMCSpline(star5["points"], a_params=star5["a_params"], closed=True).sample(120)
    bsp5_c = CubicInterpolatingBSpline(star5["points"], closed=True, parameterization="centripetal").sample(120)
    bsp5_h = CubicInterpolatingBSpline(star5["points"], closed=True, parameterization="chord").sample(120)

    fig, (ax_g, ax_k) = plt.subplots(1, 2, figsize=(12.2, 4.8), dpi=220)
    plot_curve_and_curvature(ax_g, ax_k, lmc5, star5["points"], True, "G2-LMC Spline", "#1f4e79", "-", None, True)
    plot_curve_and_curvature(ax_g, ax_k, bsp5_c, star5["points"], True, "Cubic B-Spline (Centripetal)", "#d95f02", "--", None, False)
    plot_curve_and_curvature(ax_g, ax_k, bsp5_h, star5["points"], True, "Cubic B-Spline (Chord)", "#1b9e77", "-.", None, False)
    ax_g.set_aspect("equal", adjustable="datalim")
    ax_g.set_title("5-Pointed Star (10 pts) — Contour Comparison")
    ax_g.grid(True, ls="--", alpha=0.3)
    ax_g.legend(loc="best")
    ax_k.set_title("5-Pointed Star — Peak Alignment vs. Control Points")
    ax_k.set_xlabel("Normalized Arc Length s / L")
    ax_k.set_ylabel("|κ(s)| (symlog)")
    ax_k.set_yscale("symlog", linthresh=1.0)
    ax_k.set_ylim(bottom=0.0)
    ax_k.grid(True, ls="--", alpha=0.3)
    ax_k.legend(loc="best")
    fig.tight_layout()
    fig.savefig(results_dir / "fig2_star_curvature_profiles.png", dpi=220, bbox_inches="tight")
    plt.close(fig)

    # Figure 3: Smooth S-Curve & Collinear Flat Point
    s_smooth = load_case("03_s_curve_open.json", "s_curve_smooth_open")
    s_flat = load_case("03_s_curve_open.json", "s_curve_with_flat_point")
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2), dpi=220)
    for col, (title, case) in enumerate([("Smooth S-Curve (Open)", s_smooth), ("Collinear Flat-Point S-Curve", s_flat)]):
        lmc_s = G2LMCSpline(case["points"], a_params=case["a_params"], closed=False, virtual_points=case["virtual_points"]).sample(120)
        bsp_s = CubicInterpolatingBSpline(case["points"], closed=False, parameterization="centripetal").sample(120)
        plot_curve_and_curvature(axes[0, col], axes[1, col], lmc_s, case["points"], False, "G2-LMC Spline", "#1f4e79", "-", None, True)
        plot_curve_and_curvature(axes[0, col], axes[1, col], bsp_s, case["points"], False, "Cubic B-Spline (Centripetal)", "#d95f02", "--", None, False)
        axes[0, col].set_aspect("equal", adjustable="datalim")
        axes[0, col].set_title(f"{title} — Curve")
        axes[0, col].grid(True, ls="--", alpha=0.3)
        axes[0, col].legend(loc="best")
        axes[1, col].set_title(f"{title} — |κ(s)|")
        axes[1, col].set_xlabel("Normalized Arc Length s / L")
        axes[1, col].set_ylabel("|κ(s)|")
        if col == 0:
            axes[1, col].set_yscale("symlog", linthresh=0.5)
            axes[1, col].set_ylim(bottom=0.0)
        axes[1, col].grid(True, ls="--", alpha=0.3)
        axes[1, col].legend(loc="best")
    fig.tight_layout()
    fig.savefig(results_dir / "fig3_s_curve_and_flat_point.png", dpi=220, bbox_inches="tight")
    plt.close(fig)

    # Figure 4: Non-uniform CAD Bracket (1:8 ratio) & Cam Lobe
    cad = load_case("04_cad_cam_nonuniform.json", "nonuniform_cad_bracket")
    cam = load_case("04_cad_cam_nonuniform.json", "cam_lobe_closed")
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.6), dpi=220)
    for col, (title, case) in enumerate([("1:8 Non-Uniform CAD Bracket", cad), ("Mechanical Cam Lobe (Closed)", cam)]):
        lmc_c = G2LMCSpline(case["points"], a_params=case["a_params"], closed=case["closed"], virtual_points=case.get("virtual_points")).sample(120)
        bsp_c = CubicInterpolatingBSpline(case["points"], closed=case["closed"], parameterization="centripetal").sample(120)
        bsp_u = CubicInterpolatingBSpline(case["points"], closed=case["closed"], parameterization="uniform").sample(120)
        plot_curve_and_curvature(axes[0, col], axes[1, col], lmc_c, case["points"], case["closed"], "G2-LMC Spline", "#1f4e79", "-", None, True)
        plot_curve_and_curvature(axes[0, col], axes[1, col], bsp_c, case["points"], case["closed"], "Cubic B-Spline (Centripetal)", "#d95f02", "--", None, False)
        plot_curve_and_curvature(axes[0, col], axes[1, col], bsp_u, case["points"], case["closed"], "Cubic B-Spline (Uniform)", "#7570b3", ":", None, False)
        axes[0, col].set_aspect("equal", adjustable="datalim")
        axes[0, col].set_title(f"{title} — Envelope & Overshoot")
        axes[0, col].grid(True, ls="--", alpha=0.3)
        axes[0, col].legend(loc="best")
        axes[1, col].set_title(f"{title} — |κ(s)| Oscillation")
        axes[1, col].set_xlabel("Normalized Arc Length s / L")
        axes[1, col].set_ylabel("|κ(s)|")
        if col == 1:
            axes[1, col].set_yscale("symlog", linthresh=1.0)
            axes[1, col].set_ylim(bottom=0.0)
        axes[1, col].grid(True, ls="--", alpha=0.3)
        axes[1, col].legend(loc="best")
    fig.tight_layout()
    fig.savefig(results_dir / "fig4_cad_nonuniform_overshoot.png", dpi=220, bbox_inches="tight")
    plt.close(fig)

    # Figure 5: a_i Curvature Parameter Tuning & Single-Point Perturbation Locality
    arch = load_case("05_curvature_tuning_and_locality.json", "base_arch_11v_open")
    fig, (ax_tune, ax_kap, ax_loc) = plt.subplots(1, 3, figsize=(15.0, 4.4), dpi=220)

    pts_arr = np.asarray(arch["points"], dtype=float)
    ax_tune.plot(pts_arr[:, 0], pts_arr[:, 1], "--", color="#999999", lw=1.0, label="Control Polygon")
    ax_tune.scatter(pts_arr[:, 0], pts_arr[:, 1], c="#222222", s=24, zorder=5)

    preset_styles = [
        ("uniform_soft", "a_i = 0.6 (Soft)", "#66a61e", "-."),
        ("uniform_default", "a_i = 1.0 (Default)", "#1f4e79", "-"),
        ("uniform_sharp", "a_i = 1.8 (Sharp)", "#e7298a", "--"),
        ("peak_at_center_p5", "a_5 = 2.8 (Local Peak)", "#d95f02", ":"),
    ]
    for pname, label, color, ls in preset_styles:
        s_data = G2LMCSpline(arch["points"], a_params=arch["a_presets"][pname], closed=False, virtual_points=arch["virtual_points"]).sample(120)
        pos = s_data["positions"]
        s_norm = s_data["arc_lengths"] / s_data["arc_lengths"][-1]
        ax_tune.plot(pos[:, 0], pos[:, 1], color=color, ls=ls, lw=2.0, label=label)
        ax_kap.plot(s_norm, np.abs(s_data["curvatures"]), color=color, ls=ls, lw=1.9, label=label)

    ax_tune.set_aspect("equal", adjustable="datalim")
    ax_tune.set_title("Curvature Parameter a_i Tuning")
    ax_tune.grid(True, ls="--", alpha=0.3)
    ax_tune.legend(loc="best", fontsize=7.5)

    ax_kap.set_title("Resulting |κ(s)| Under Varying a_i")
    ax_kap.set_xlabel("Normalized Arc Length s / L")
    ax_kap.set_ylabel("|κ(s)|")
    ax_kap.grid(True, ls="--", alpha=0.3)
    ax_kap.legend(loc="best", fontsize=7.5)

    seg_ids = np.arange(len(locality["g2_lmc_segment_diffs"]))
    w_bar = 0.38
    ax_loc.bar(seg_ids - w_bar / 2, locality["g2_lmc_segment_diffs"], width=w_bar, color="#1f4e79", label="G2-LMC Spline")
    ax_loc.bar(seg_ids + w_bar / 2, locality["cubic_bspline_segment_diffs"], width=w_bar, color="#d95f02", label="Cubic B-Spline")
    ax_loc.set_xticks(seg_ids)
    ax_loc.set_xlabel("Segment Index i")
    ax_loc.set_ylabel("Max Segment Displacement")
    ax_loc.set_title("Single-Point Perturbation (p_5) Locality")
    ax_loc.grid(True, axis="y", ls="--", alpha=0.3)
    ax_loc.legend(loc="best")

    fig.tight_layout()
    fig.savefig(results_dir / "fig5_a_tuning_and_locality.png", dpi=220, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    results_dir = ROOT / "results"
    rows = run_quantitative_benchmark(results_dir)
    locality = run_locality_benchmark(results_dir)
    generate_figures(results_dir, locality)

    print(f"Benchmark completed: {len(rows)} evaluations saved to {results_dir}")
    print("Locality G2-LMC diffs:", [round(x, 6) for x in locality["g2_lmc_segment_diffs"]])
    print("Locality Cubic B-Spline diffs:", [round(x, 6) for x in locality["cubic_bspline_segment_diffs"]])


if __name__ == "__main__":
    main()
