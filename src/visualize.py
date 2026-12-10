"""
Visualization utilities for G2-LMC splines and curvature combs (Task 3).
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Dict, Optional, Sequence
import numpy as np

from .g2_lmc_spline import G2LMCSpline


def compute_curvature_comb(
    positions: np.ndarray,
    tangents: np.ndarray,
    curvatures: np.ndarray,
    scale: float,
    stride: int = 3,
) -> tuple[np.ndarray, np.ndarray]:
    """Return base points and tip points for a 2D curvature comb along the curve."""
    pts = positions[::stride]
    vels = tangents[::stride]
    kaps = curvatures[::stride]
    norms = np.maximum(np.linalg.norm(vels, axis=1, keepdims=True), 1e-12)
    unit_t = vels / norms
    # Left-hand normal (-ty, tx); positive kappa bends left, comb extends outward (-normal * kappa)
    normals = np.column_stack([-unit_t[:, 1], unit_t[:, 0]])
    tips = pts - normals * (kaps[:, None] * scale)
    return pts, tips


def plot_curve_and_curvature(
    ax_geo,
    ax_kap,
    sampled: Dict[str, np.ndarray],
    points: Sequence[Sequence[float]],
    closed: bool,
    label: str,
    color: str,
    linestyle: str = "-",
    comb_scale: Optional[float] = None,
    show_control_polygon: bool = True,
) -> None:
    """Plot 2D curve + optional curvature comb on ax_geo, and |kappa(s)| on ax_kap."""
    pos = sampled["positions"]
    tan = sampled["tangents"]
    kap = sampled["curvatures"]
    s = sampled["arc_lengths"]
    s_norm = s / max(float(s[-1]), 1e-12)
    pts = np.asarray(points, dtype=float)

    if show_control_polygon:
        poly = np.vstack([pts, pts[0]]) if closed else pts
        ax_geo.plot(poly[:, 0], poly[:, 1], "--", color="#999999", lw=1.0, alpha=0.8, label="Control Polygon")
        ax_geo.scatter(pts[:, 0], pts[:, 1], c="#222222", s=28, zorder=5, label="Control Points")

    ax_geo.plot(pos[:, 0], pos[:, 1], linestyle=linestyle, color=color, lw=2.2, label=label, zorder=4)

    if comb_scale is not None and comb_scale > 0.0:
        base, tip = compute_curvature_comb(pos, tan, kap, scale=comb_scale, stride=4)
        for b, t_pt in zip(base, tip):
            ax_geo.plot([b[0], t_pt[0]], [b[1], t_pt[1]], color=color, lw=0.65, alpha=0.45)
        ax_geo.plot(tip[:, 0], tip[:, 1], color=color, lw=0.9, alpha=0.65)

    ax_kap.plot(s_norm, np.abs(kap), linestyle=linestyle, color=color, lw=2.0, label=label)
    joint_s = s_norm[sampled["joint_indices"]]
    for j_idx, js in enumerate(joint_s):
        ax_kap.axvline(js, color="#bbbbbb", ls=":", lw=0.8, zorder=1, label="Control Point s_i" if j_idx == 0 and show_control_polygon else None)


def render_single_case(
    points: Sequence[Sequence[float]],
    a_params: Optional[Sequence[float]],
    closed: bool,
    virtual_points: Optional[Dict[str, Sequence[float]]],
    title: str,
    out_path: Optional[Path] = None,
    show: bool = False,
) -> None:
    """Render geometry + curvature comb alongside |kappa(s)| profile for one case."""
    import matplotlib
    if not show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    spline = G2LMCSpline(points, a_params=a_params, closed=closed, virtual_points=virtual_points)
    sampled = spline.sample(120)
    bbox = np.ptp(sampled["positions"], axis=0)
    max_kap = max(float(np.max(np.abs(sampled["curvatures"]))), 1e-6)
    comb_scale = 0.16 * float(np.max(bbox)) / max_kap

    fig, (ax_geo, ax_kap) = plt.subplots(1, 2, figsize=(11.5, 4.6), dpi=180)
    plot_curve_and_curvature(
        ax_geo, ax_kap, sampled, points, closed,
        label="G2-LMC Spline", color="#1f4e79", comb_scale=comb_scale, show_control_polygon=True,
    )
    ax_geo.set_aspect("equal", adjustable="datalim")
    ax_geo.set_title(f"{title} — Curve & Curvature Comb")
    ax_geo.grid(True, ls="--", alpha=0.3)
    ax_geo.legend(loc="best", fontsize=8)

    ax_kap.set_title(f"{title} — |κ(s)| Profile")
    ax_kap.set_xlabel("Normalized Arc Length s / L")
    ax_kap.set_ylabel("|κ(s)|")
    ax_kap.grid(True, ls="--", alpha=0.3)
    ax_kap.legend(loc="best", fontsize=8)
    fig.tight_layout()

    if out_path is not None:
        out_path.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(out_path, dpi=220, bbox_inches="tight")
    if show:
        plt.show()
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Visualize a G2-LMC spline dataset case.")
    parser.add_argument("--dataset", type=str, default="datasets/02_star_closed.json")
    parser.add_argument("--case", type=str, default=None)
    parser.add_argument("--out", type=str, default="results/preview.png")
    parser.add_argument("--show", action="store_true")
    args = parser.parse_args()

    data = json.loads(Path(args.dataset).read_text(encoding="utf-8"))
    case = data["cases"][0] if args.case is None else next(c for c in data["cases"] if c["name"] == args.case)
    a_params = case.get("a_params") or case["a_presets"]["uniform_default"]
    render_single_case(
        case["points"],
        a_params=a_params,
        closed=case["closed"],
        virtual_points=case.get("virtual_points"),
        title=case["name"],
        out_path=Path(args.out),
        show=args.show,
    )
    print(f"Saved preview to {args.out}")


if __name__ == "__main__":
    main()
