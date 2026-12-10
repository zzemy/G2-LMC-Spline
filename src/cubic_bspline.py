"""
Ordinary C2 Cubic B-Spline Interpolation baseline for curvature benchmarking.
"""

from __future__ import annotations

from typing import Dict, List, Sequence
import numpy as np
from scipy.interpolate import make_interp_spline

from .metrics import compute_curvature_metrics


class CubicInterpolatingBSpline:
    """Standard C2 interpolating cubic B-spline with chord or centripetal knots."""

    def __init__(
        self,
        points: Sequence[Sequence[float]],
        closed: bool = True,
        parameterization: str = "centripetal",
        open_bc: str = "not-a-knot",
    ) -> None:
        self.points = np.asarray(points, dtype=float)
        self.k = len(self.points)
        if self.k < 4 and closed:
            raise ValueError("Closed cubic B-spline requires at least 4 points.")
        if self.k < 3:
            raise ValueError("At least 3 points are required.")
        self.closed = bool(closed)
        self.parameterization = parameterization
        self.open_bc = open_bc

        pts = np.vstack([self.points, self.points[0]]) if self.closed else self.points
        diffs = np.linalg.norm(np.diff(pts, axis=0), axis=1)
        if parameterization == "centripetal":
            steps = np.sqrt(np.maximum(diffs, 1e-12))
        elif parameterization == "chord":
            steps = np.maximum(diffs, 1e-12)
        elif parameterization == "uniform":
            steps = np.ones_like(diffs)
        else:
            raise ValueError(f"Unknown parameterization: {parameterization}")

        u = np.concatenate([[0.0], np.cumsum(steps)])
        u /= u[-1]
        self.u_knots = u

        bc = "periodic" if self.closed else self.open_bc
        self.spline = make_interp_spline(self.u_knots, pts, k=3, bc_type=bc)
        self.d1 = self.spline.derivative(1)
        self.d2 = self.spline.derivative(2)

    def sample(self, samples_per_segment: int = 120) -> Dict[str, np.ndarray]:
        """Sample position, tangent, and exact analytical curvature across all spans."""
        num_segs = len(self.u_knots) - 1
        all_pts, all_vel, all_kap, seg_pts, seg_kap = [], [], [], [], []
        joint_indices: List[int] = []

        for seg_idx in range(num_segs):
            us = np.linspace(self.u_knots[seg_idx], self.u_knots[seg_idx + 1], samples_per_segment)
            pos = self.spline(us)
            vel = self.d1(us)
            acc = self.d2(us)
            speed = np.maximum(np.linalg.norm(vel, axis=1), 1e-12)
            det = vel[:, 0] * acc[:, 1] - vel[:, 1] * acc[:, 0]
            kap = det / (speed**3)

            seg_pts.append(pos)
            seg_kap.append(kap)
            if seg_idx == 0:
                joint_indices.append(0)
                all_pts.append(pos)
                all_vel.append(vel)
                all_kap.append(kap)
            else:
                joint_indices.append(sum(len(x) for x in all_pts) - 1)
                all_pts.append(pos[1:])
                all_vel.append(vel[1:])
                all_kap.append(kap[1:])

        if not self.closed:
            joint_indices.append(sum(len(x) for x in all_pts) - 1)

        positions = np.vstack(all_pts)
        tangents = np.vstack(all_vel)
        curvatures = np.concatenate(all_kap)
        arc_diffs = np.linalg.norm(np.diff(positions, axis=0), axis=1)
        arc_lengths = np.concatenate([[0.0], np.cumsum(arc_diffs)])
        return {
            "positions": positions,
            "tangents": tangents,
            "curvatures": curvatures,
            "arc_lengths": arc_lengths,
            "joint_indices": np.asarray(joint_indices, dtype=int),
            "segment_positions": seg_pts,
            "segment_curvatures": seg_kap,
        }

    def compute_metrics(self, samples_per_segment: int = 120) -> Dict[str, float]:
        """Compute curvature extrema alignment and continuity metrics."""
        return compute_curvature_metrics(self.sample(samples_per_segment), closed=self.closed)
