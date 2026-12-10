"""
G2 Interpolating Spline with Local Maximum Curvature (SIGGRAPH Asia 2025).

Reference:
    Bowen Jiang and Renjie Chen, "G2 Interpolating Spline with Local Maximum
    Curvature", ACM Transactions on Graphics, Vol. 44, No. 6, Article 229, 2025.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Dict, List, Optional, Sequence, Tuple
import numpy as np

from .metrics import compute_curvature_metrics


def _det2(a: np.ndarray, b: np.ndarray) -> float:
    """Return 2D cross product det([a, b]) = a_x * b_y - a_y * b_x."""
    return float(a[0] * b[1] - a[1] * b[0])


def solve_kappa_cubic(pm: np.ndarray, p: np.ndarray, pp: np.ndarray) -> float:
    """Solve <r'(t), r''(t)> = 0 for unique t in (0, 1) with r(0)=pm, r(t)=p, r(1)=pp."""
    d20 = pp - pm
    d01 = pm - p
    c3 = float(np.dot(d20, d20))
    c2 = 3.0 * float(np.dot(d20, d01))
    c1 = float(np.dot(3.0 * pm - 2.0 * p - pp, d01))
    c0 = -float(np.dot(d01, d01))
    roots = np.roots([c3, c2, c1, c0])
    real_roots = [
        float(r.real)
        for r in roots
        if abs(r.imag) < 1e-9 and 1e-9 < float(r.real) < 1.0 - 1e-9
    ]
    if real_roots:
        return real_roots[0]

    # Bisection fallback if polynomial roots suffer near-degenerate conditioning
    def poly(t: float) -> float:
        return ((c3 * t + c2) * t + c1) * t + c0

    lo, hi = 1e-9, 1.0 - 1e-9
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if poly(mid) < 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def eval_B_vw(t: float, v: float, w: float) -> Tuple[float, float, float]:
    """
    Evaluate the quartic Bezier blending function B_{v,w}(t) and its 1st/2nd
    derivatives with respect to t in [0, 1] for shape parameters v, w in (0, 0.5].
    """
    if t <= 0.0:
        return 1.0, 0.0, -3.0 / (8.0 * v * v)
    if t >= 1.0:
        return 0.0, 0.0, 3.0 / (8.0 * w * w)

    def x_and_derivs(u: float) -> Tuple[float, float, float]:
        om = 1.0 - u
        x = (
            4.0 * v * u * (om**3)
            + 3.0 * (u**2) * (om**2)
            + 4.0 * (1.0 - w) * (u**3) * om
            + u**4
        )
        dx = 4.0 * (
            v * (om**3)
            + 3.0 * (0.5 - v) * u * (om**2)
            + 3.0 * (0.5 - w) * (u**2) * om
            + w * (u**3)
        )
        ddx = 12.0 * (
            (0.5 - 2.0 * v) * (om**2)
            + 2.0 * (v - w) * u * om
            + (2.0 * w - 0.5) * (u**2)
        )
        return x, dx, ddx

    lo, hi = 0.0, 1.0
    u = float(t)
    for _ in range(30):
        x, dx, _ = x_and_derivs(u)
        err = x - t
        if abs(err) < 1e-14:
            break
        if err < 0.0:
            lo = u
        else:
            hi = u
        u_new = u - err / max(dx, 1e-15)
        u = u_new if (lo < u_new < hi) else 0.5 * (lo + hi)

    _, dx, ddx = x_and_derivs(u)
    y = 1.0 - 3.0 * (u**2) + 2.0 * (u**3)
    dy = -6.0 * u * (1.0 - u)
    ddy = -6.0 + 12.0 * u
    bp = dy / dx
    bpp = (ddy * dx - ddx * dy) / (dx**3)
    return y, bp, bpp


def _max_u_in_cone(
    p: np.ndarray,
    rp: np.ndarray,
    rpp: np.ndarray,
    a_val: float,
    target_p: np.ndarray,
    d1: np.ndarray,
    d2: np.ndarray,
    sign: int,
    eta: float,
) -> float:
    """Return scaled feasible parameter u (with given sign) inside right-angle cone."""
    u_lim = 1.0
    for d in (d1, d2):
        A = 0.5 * a_val * float(np.dot(rpp, d))
        B = float(np.dot(rp, d))
        C = float(np.dot(p - target_p, d))
        if abs(A) < 1e-12:
            if sign * B < 0.0:
                root = -C / B
                if sign * root > 0.0:
                    u_lim = min(u_lim, abs(root))
        else:
            disc = B * B - 4.0 * A * C
            if disc >= 0.0:
                sq = math.sqrt(disc)
                for r in ((-B - sq) / (2.0 * A), (-B + sq) / (2.0 * A)):
                    if sign * r > 1e-10:
                        u_lim = min(u_lim, abs(r))
    return float(sign) * eta * u_lim


def _lmc_right_coeffs(
    c1: np.ndarray,
    A2: np.ndarray,
    d_R: np.ndarray,
    D_R: np.ndarray,
) -> Tuple[float, float, float, float, float]:
    """Precompute quadratic LMC coefficients at segment start t=0."""
    n_c1 = float(np.dot(c1, c1))
    det_c1_dR = _det2(c1, d_R)
    alpha = -72.0 * _det2(c1, D_R) * n_c1 + 72.0 * float(np.dot(c1, d_R)) * _det2(c1, A2)
    beta = -96.0 * det_c1_dR * n_c1
    gamma = 27.0 * det_c1_dR * n_c1 - 27.0 * float(np.dot(c1, d_R)) * det_c1_dR
    return 64.0 * _det2(c1, A2), -24.0 * det_c1_dR, alpha, beta, gamma


def _lmc_left_coeffs(
    c1: np.ndarray,
    A2: np.ndarray,
    d_L: np.ndarray,
    D_L: np.ndarray,
) -> Tuple[float, float, float, float, float]:
    """Precompute quadratic LMC coefficients at segment end t=1."""
    n_c1 = float(np.dot(c1, c1))
    det_c1_dL = _det2(c1, d_L)
    alpha = 72.0 * _det2(c1, D_L) * n_c1 - 72.0 * float(np.dot(c1, d_L)) * _det2(c1, A2)
    beta = -96.0 * det_c1_dL * n_c1
    gamma = 27.0 * det_c1_dL * n_c1 - 27.0 * float(np.dot(c1, d_L)) * det_c1_dL
    return 64.0 * _det2(c1, A2), 24.0 * det_c1_dL, alpha, beta, gamma


def _eval_lmc_sign(coeffs: Tuple[float, float, float, float, float], param: float) -> float:
    k_a, k_b, alpha, beta, gamma = coeffs
    k_sign = k_a * (param**2) + k_b
    kp_sign = (alpha * param + beta) * param + gamma
    return k_sign * kp_sign


def _default_virtual_endpoints(pts: List[np.ndarray]) -> Tuple[np.ndarray, np.ndarray]:
    """Extrapolate smooth virtual endpoints p_0 and p_{k+1} when not supplied."""
    if len(pts) < 3:
        return 2.0 * pts[0] - pts[1], 2.0 * pts[-1] - pts[-2]

    def extrap(p_a: np.ndarray, p_b: np.ndarray, p_c: np.ndarray) -> np.ndarray:
        area = abs(_det2(p_b - p_a, p_c - p_b))
        if area < 1e-10 * np.linalg.norm(p_b - p_a) * np.linalg.norm(p_c - p_b):
            return 2.0 * p_a - p_b
        t = solve_kappa_cubic(p_a, p_b, p_c)
        q = (p_b - ((1.0 - t) ** 2) * p_a - (t**2) * p_c) / (2.0 * t * (1.0 - t))
        u = -0.35
        return ((1.0 - u) ** 2) * p_a + 2.0 * u * (1.0 - u) * q + (u**2) * p_c

    p0 = extrap(pts[0], pts[1], pts[2])
    p_last = extrap(pts[-1], pts[-2], pts[-3])
    return p0, p_last


@dataclass
class LocalFrame:
    """Local quadratic Bezier reference and interpolant data at control point p_i."""

    is_flat: bool
    t_i: float
    rp: np.ndarray
    rpp: np.ndarray
    u0: float
    u2: float
    s_i: float
    a_i: float
    p: np.ndarray
    f0: np.ndarray
    f1: np.ndarray
    f2: np.ndarray

    def eval_F(self, tau: float) -> np.ndarray:
        u = self.u0 + (self.u2 - self.u0) * tau
        return self.p + u * self.rp + 0.5 * self.a_i * (u**2) * self.rpp

    def eval_F_derivs(self, tau: float) -> Tuple[np.ndarray, np.ndarray]:
        du = self.u2 - self.u0
        u = self.u0 + du * tau
        fp = du * (self.rp + self.a_i * u * self.rpp)
        fpp = (du**2) * self.a_i * self.rpp
        return fp, fpp


@dataclass
class SplineSegment:
    """Blended curve segment C_i(t) connecting p_i to p_{i+1} for t in [0, 1]."""

    index: int
    frame_a: LocalFrame
    frame_b: LocalFrame
    v: float
    w: float

    def evaluate(self, t: float) -> Tuple[np.ndarray, np.ndarray, np.ndarray, float]:
        """Return (position, C'(t), C''(t), signed_curvature) at parameter t in [0, 1]."""
        B, Bp, Bpp = eval_B_vw(float(t), self.v, self.w)
        sa = self.frame_a.s_i
        sb = self.frame_b.s_i
        ta = sa + (1.0 - sa) * t
        tb = sb * t

        ga = self.frame_a.eval_F(ta)
        gb = self.frame_b.eval_F(tb)
        fp_a, fpp_a = self.frame_a.eval_F_derivs(ta)
        fp_b, fpp_b = self.frame_b.eval_F_derivs(tb)

        gap = (1.0 - sa) * fp_a
        gapp = ((1.0 - sa) ** 2) * fpp_a
        gbp = sb * fp_b
        gbpp = (sb**2) * fpp_b

        pos = ga * B + gb * (1.0 - B)
        vel = gap * B + gbp * (1.0 - B) + (ga - gb) * Bp
        acc = gapp * B + gbpp * (1.0 - B) + 2.0 * (gap - gbp) * Bp + (ga - gb) * Bpp
        speed = float(np.linalg.norm(vel))
        kappa = _det2(vel, acc) / max(speed**3, 1e-18)
        return pos, vel, acc, kappa


class G2LMCSpline:
    """Constructive G2 interpolating spline with local maximum curvature at control points."""

    def __init__(
        self,
        points: Sequence[Sequence[float]],
        a_params: Optional[Sequence[float]] = None,
        closed: bool = True,
        virtual_points: Optional[Dict[str, Sequence[float]]] = None,
        eta: float = 0.45,
    ) -> None:
        self.points = [np.asarray(p, dtype=float) for p in points]
        self.k = len(self.points)
        if self.k < 3:
            raise ValueError("At least 3 control points are required.")
        self.closed = bool(closed)
        self.eta = float(eta)
        self.a_params = [1.0] * self.k if a_params is None else [float(a) for a in a_params]
        if len(self.a_params) != self.k or any(a <= 0.0 for a in self.a_params):
            raise ValueError("a_params must match points length with strictly positive values.")

        if not self.closed:
            if virtual_points is not None:
                self.p0 = np.asarray(virtual_points["p0"], dtype=float)
                self.p_last = np.asarray(virtual_points["p_last_plus_1"], dtype=float)
            else:
                self.p0, self.p_last = _default_virtual_endpoints(self.points)
        else:
            self.p0 = None
            self.p_last = None

        self.frames: List[LocalFrame] = []
        self.segments: List[SplineSegment] = []
        self.max_ortho_err: float = 0.0
        self._build()

    def _triplet(self, i: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        if self.closed:
            return self.points[(i - 1) % self.k], self.points[i], self.points[(i + 1) % self.k]
        pm = self.p0 if i == 0 else self.points[i - 1]
        pp = self.p_last if i == self.k - 1 else self.points[i + 1]
        return pm, self.points[i], pp

    def _build(self) -> None:
        raw_frames: List[Tuple[bool, float, np.ndarray, np.ndarray]] = []
        for i in range(self.k):
            pm, p, pp = self._triplet(i)
            area = abs(_det2(p - pm, pp - p))
            scale = float(np.linalg.norm(p - pm) * np.linalg.norm(pp - p))
            if area < 1e-9 * max(scale, 1e-12):
                tangent = pp - pm
                t_i = float(np.linalg.norm(p - pm) / max(float(np.linalg.norm(tangent)), 1e-12))
                raw_frames.append((True, t_i, tangent, np.zeros(2)))
            else:
                t_i = solve_kappa_cubic(pm, p, pp)
                q_i = (p - ((1.0 - t_i) ** 2) * pm - (t_i**2) * pp) / (2.0 * t_i * (1.0 - t_i))
                rp = 2.0 * (1.0 - t_i) * (q_i - pm) + 2.0 * t_i * (pp - q_i)
                rpp = 2.0 * (pm - 2.0 * q_i + pp)
                ortho = abs(float(np.dot(rp, rpp))) / (float(np.linalg.norm(rp)) * float(np.linalg.norm(rpp)))
                self.max_ortho_err = max(self.max_ortho_err, ortho)
                raw_frames.append((False, t_i, rp, rpp))

        num_segs = self.k if self.closed else self.k - 1
        u0s = [0.0] * self.k
        u2s = [0.0] * self.k

        for i in range(num_segs):
            j = (i + 1) % self.k
            flat_i, ti, rpi, rppi = raw_frames[i]
            flat_j, tj, rpj, rppj = raw_frames[j]

            if flat_i and flat_j:
                u2s[i] = 0.35
                u0s[j] = -0.35
            elif flat_i:
                u2s[i] = 0.35 * float(np.linalg.norm(self.points[j] - self.points[i]) / max(float(np.linalg.norm(rpi)), 1e-12))
                if self.a_params[j] > 1.0:
                    u0s[j] = -tj / self.a_params[j]
                else:
                    u0s[j] = _max_u_in_cone(self.points[j], rpj, rppj, self.a_params[j], self.points[i], rpi, self.points[j] - self.points[i], -1, self.eta)
            elif flat_j:
                if self.a_params[i] > 1.0:
                    u2s[i] = (1.0 - ti) / self.a_params[i]
                else:
                    u2s[i] = _max_u_in_cone(self.points[i], rpi, rppi, self.a_params[i], self.points[j], -rpj, self.points[i] - self.points[j], +1, self.eta)
                u0s[j] = -0.35 * float(np.linalg.norm(self.points[j] - self.points[i]) / max(float(np.linalg.norm(rpj)), 1e-12))
            else:
                u2s[i] = _max_u_in_cone(self.points[i], rpi, rppi, self.a_params[i], self.points[j], -rpj, rppj, +1, self.eta)
                u0s[j] = _max_u_in_cone(self.points[j], rpj, rppj, self.a_params[j], self.points[i], rpi, rppi, -1, self.eta)

        if not self.closed:
            t0 = raw_frames[0][1]
            tend = raw_frames[-1][1]
            u0s[0] = -abs(u2s[0]) * (t0 / max(1.0 - t0, 1e-6))
            u2s[-1] = abs(u0s[-1]) * ((1.0 - tend) / max(tend, 1e-6))

        self.frames = []
        for i in range(self.k):
            is_flat, ti, rp, rpp = raw_frames[i]
            u0, u2 = u0s[i], u2s[i]
            s_i = -u0 / (u2 - u0)
            p = self.points[i]
            a_i = self.a_params[i]
            f0 = p + u0 * rp + 0.5 * a_i * (u0**2) * rpp
            f2 = p + u2 * rp + 0.5 * a_i * (u2**2) * rpp
            f1 = (p - ((1.0 - s_i) ** 2) * f0 - (s_i**2) * f2) / (2.0 * (1.0 - s_i) * s_i)
            self.frames.append(LocalFrame(is_flat, ti, rp, rpp, u0, u2, s_i, a_i, p, f0, f1, f2))

        vs = [0.5] * num_segs
        ws = [0.5] * num_segs

        vtx_range = range(self.k) if self.closed else range(1, self.k - 1)
        for i in vtx_range:
            prev_seg = (i - 1) % self.k
            curr_seg = i
            prev_vtx = (i - 1) % self.k
            next_vtx = (i + 1) % self.k

            fi = self.frames[i]
            if fi.is_flat:
                ws[prev_seg] = 0.5
                vs[curr_seg] = 0.5
                continue

            Fpi, Fppi = fi.eval_F_derivs(fi.s_i)
            f_prev2 = self.frames[prev_vtx].f2
            f_next0 = self.frames[next_vtx].f0

            lhs = _det2(Fpi, f_prev2 - fi.p) / (fi.s_i**2)
            rhs = _det2(Fpi, f_next0 - fi.p) / ((1.0 - fi.s_i) ** 2)
            if lhs * rhs <= 0.0:
                raise RuntimeError(f"G2 continuity sign mismatch at vertex {i}: lhs={lhs}, rhs={rhs}")
            rho_i = math.sqrt(rhs / lhs)
            w_max = min(0.5, 0.5 / rho_i)

            fp_next0, _ = self.frames[next_vtx].eval_F_derivs(0.0)
            c1_r = (1.0 - fi.s_i) * Fpi
            right_c = _lmc_right_coeffs(
                c1_r,
                ((1.0 - fi.s_i) ** 2) * Fppi,
                fi.p - f_next0,
                c1_r - self.frames[next_vtx].s_i * fp_next0,
            )

            fp_prev1, _ = self.frames[prev_vtx].eval_F_derivs(1.0)
            c1_l = fi.s_i * Fpi
            left_c = _lmc_left_coeffs(
                c1_l,
                (fi.s_i**2) * Fppi,
                f_prev2 - fi.p,
                (1.0 - self.frames[prev_vtx].s_i) * fp_prev1 - c1_l,
            )

            for scale in np.linspace(1.0, 0.02, 200):
                w = w_max * float(scale)
                v = rho_i * w
                if _eval_lmc_sign(right_c, v) < 0.0 and _eval_lmc_sign(left_c, w) > 0.0:
                    ws[prev_seg] = w
                    vs[curr_seg] = v
                    break

        if not self.closed:
            f0 = self.frames[0]
            if not f0.is_flat:
                Fpi, Fppi = f0.eval_F_derivs(f0.s_i)
                fp_next0, _ = self.frames[1].eval_F_derivs(0.0)
                c1_r = (1.0 - f0.s_i) * Fpi
                right_c = _lmc_right_coeffs(
                    c1_r,
                    ((1.0 - f0.s_i) ** 2) * Fppi,
                    f0.p - self.frames[1].f0,
                    c1_r - self.frames[1].s_i * fp_next0,
                )
                for v in np.linspace(0.5, 0.02, 200):
                    if _eval_lmc_sign(right_c, float(v)) < 0.0:
                        vs[0] = float(v)
                        break

            fn = self.frames[-1]
            if not fn.is_flat:
                Fpi, Fppi = fn.eval_F_derivs(fn.s_i)
                fp_prev1, _ = self.frames[-2].eval_F_derivs(1.0)
                c1_l = fn.s_i * Fpi
                left_c = _lmc_left_coeffs(
                    c1_l,
                    (fn.s_i**2) * Fppi,
                    self.frames[-2].f2 - fn.p,
                    (1.0 - self.frames[-2].s_i) * fp_prev1 - c1_l,
                )
                for w in np.linspace(0.5, 0.02, 200):
                    if _eval_lmc_sign(left_c, float(w)) > 0.0:
                        ws[-1] = float(w)
                        break

        self.segments = [
            SplineSegment(i, self.frames[i], self.frames[(i + 1) % self.k], vs[i], ws[i])
            for i in range(num_segs)
        ]

    def sample(self, samples_per_segment: int = 120) -> Dict[str, np.ndarray]:
        """Sample full spline returning positions, tangents, curvatures, arc_lengths, and joint indices."""
        ts = np.linspace(0.0, 1.0, samples_per_segment)
        all_pts, all_vel, all_kap, seg_pts, seg_kap = [], [], [], [], []
        joint_sample_indices = []

        for seg_idx, seg in enumerate(self.segments):
            pts_s, vel_s, kap_s = [], [], []
            for t in ts:
                p, v, _, kap = seg.evaluate(float(t))
                pts_s.append(p)
                vel_s.append(v)
                kap_s.append(kap)
            pts_arr = np.asarray(pts_s)
            vel_arr = np.asarray(vel_s)
            kap_arr = np.asarray(kap_s)
            seg_pts.append(pts_arr)
            seg_kap.append(kap_arr)

            if seg_idx == 0:
                joint_sample_indices.append(0)
                all_pts.append(pts_arr)
                all_vel.append(vel_arr)
                all_kap.append(kap_arr)
            else:
                joint_sample_indices.append(sum(len(x) for x in all_pts) - 1)
                all_pts.append(pts_arr[1:])
                all_vel.append(vel_arr[1:])
                all_kap.append(kap_arr[1:])

        if not self.closed:
            joint_sample_indices.append(sum(len(x) for x in all_pts) - 1)

        positions = np.vstack(all_pts)
        tangents = np.vstack(all_vel)
        curvatures = np.concatenate(all_kap)

        diffs = np.linalg.norm(np.diff(positions, axis=0), axis=1)
        arc_lengths = np.concatenate([[0.0], np.cumsum(diffs)])
        return {
            "positions": positions,
            "tangents": tangents,
            "curvatures": curvatures,
            "arc_lengths": arc_lengths,
            "joint_indices": np.asarray(joint_sample_indices, dtype=int),
            "segment_positions": seg_pts,
            "segment_curvatures": seg_kap,
        }

    def compute_metrics(self, samples_per_segment: int = 120) -> Dict[str, float]:
        """Compute G2 continuity error, extraneous curvature extrema, and peak alignment."""
        sampled = self.sample(samples_per_segment)
        flat_mask = [f.is_flat for f in self.frames]
        metrics = compute_curvature_metrics(sampled, closed=self.closed, flat_mask=flat_mask)
        metrics["max_ortho_err"] = self.max_ortho_err
        return metrics
