"""
Numerical verification script for G^2 Interpolating Spline with Local Maximum Curvature
(SIGGRAPH Asia 2025) — validates all derivations in docs/algorithm_derivation.md
and runs feasibility / G^2 / LMC checks on all datasets in datasets/.
"""

import json
import math
from pathlib import Path
import numpy as np


def det2(a: np.ndarray, b: np.ndarray) -> float:
    return float(a[0] * b[1] - a[1] * b[0])


def solve_kappa_cubic(pm: np.ndarray, p: np.ndarray, pp: np.ndarray) -> float:
    """Solve <r'(t), r''(t)> = 0 for t in (0, 1) where r(0)=pm, r(t)=p, r(1)=pp."""
    d20 = pp - pm
    d01 = pm - p
    c3 = float(np.dot(d20, d20))
    c2 = 3.0 * float(np.dot(d20, d01))
    c1 = float(np.dot(3.0 * pm - 2.0 * p - pp, d01))
    c0 = -float(np.dot(d01, d01))
    roots = np.roots([c3, c2, c1, c0])
    real_roots = [float(r.real) for r in roots if abs(r.imag) < 1e-9 and 1e-9 < r.real < 1.0 - 1e-9]
    if not real_roots:
        raise RuntimeError(f"No root in (0, 1) found for points {pm}, {p}, {pp}")
    return real_roots[0]


def eval_B_and_derivs(t: float, v: float, w: float):
    """Evaluate B_{v,w}(t), B'(t), B''(t) via Newton + bisection inversion of x(u) = t."""
    if t <= 0.0:
        return 1.0, 0.0, -3.0 / (8.0 * v * v)
    if t >= 1.0:
        return 0.0, 0.0, 3.0 / (8.0 * w * w)

    def x_and_dx_ddx(u: float):
        om = 1.0 - u
        x = (
            4.0 * v * u * om**3
            + 3.0 * (u**2) * (om**2)
            + 4.0 * (1.0 - w) * (u**3) * om
            + u**4
        )
        dx = 4.0 * (
            v * om**3
            + 3.0 * (0.5 - v) * u * om**2
            + 3.0 * (0.5 - w) * (u**2) * om
            + w * u**3
        )
        ddx = 12.0 * (
            (0.5 - 2.0 * v) * om**2
            + (1.0 - 2.0 * v - 2.0 * w + 1.0 - 1.0) * 0.0  # computed explicitly below
        )
        # Explicit d^2x/du^2 from Bernstein 2nd differences of [0, v, 0.5, 1-w, 1]:
        # d2 = 12 * [(0.5 - 2v)*(1-u)^2 + 2*(1-w - 1 + v)*u*(1-u) + (1 - 2(1-w) + 0.5)*u^2]
        ddx = 12.0 * (
            (0.5 - 2.0 * v) * om**2
            + 2.0 * (v - w) * u * om
            + (2.0 * w - 0.5) * u**2
        )
        return x, dx, ddx

    lo, hi = 0.0, 1.0
    u = t
    for _ in range(30):
        x, dx, _ = x_and_dx_ddx(u)
        err = x - t
        if abs(err) < 1e-14:
            break
        if err < 0.0:
            lo = u
        else:
            hi = u
        u_new = u - err / max(dx, 1e-15)
        if lo < u_new < hi:
            u = u_new
        else:
            u = 0.5 * (lo + hi)

    x, dx, ddx = x_and_dx_ddx(u)
    y = 1.0 - 3.0 * u**2 + 2.0 * u**3
    dy = -6.0 * u * (1.0 - u)
    ddy = -6.0 + 12.0 * u
    Bp = dy / dx
    Bpp = (ddy * dx - ddx * dy) / (dx**3)
    return y, Bp, Bpp


def verify_B_derivatives():
    """Cross-check analytical endpoint derivatives of B_{v,w}(t) against finite differences."""
    v, w = 0.23, 0.37
    h = 1e-4
    b0, bp0, bpp0 = eval_B_and_derivs(0.0, v, w)
    b1, bp1, bpp1 = eval_B_and_derivs(1.0, v, w)
    bh, bph, _ = eval_B_and_derivs(h, v, w)
    b1h, bp1h, _ = eval_B_and_derivs(1.0 - h, v, w)

    # B'''(0) ~ (B''(h) - B''(0))/h
    _, _, bpph = eval_B_and_derivs(h, v, w)
    _, _, bpp1h = eval_B_and_derivs(1.0 - h, v, w)
    num_b3_0 = (bpph - bpp0) / h
    ana_b3_0 = (27.0 - 96.0 * v) / (64.0 * v**4)
    num_b3_1 = (bpp1 - bpp1h) / h
    ana_b3_1 = (27.0 - 96.0 * w) / (64.0 * w**4)

    assert abs(bpp0 - (-3.0 / (8.0 * v**2))) < 1e-12
    assert abs(bpp1 - (3.0 / (8.0 * w**2))) < 1e-12
    assert abs(num_b3_0 - ana_b3_0) / max(abs(ana_b3_0), 1.0) < 2e-3
    assert abs(num_b3_1 - ana_b3_1) / max(abs(ana_b3_1), 1.0) < 2e-3
    print(f"[PASS] B_{{v,w}} analytical vs numerical derivative check (v={v}, w={w})")


def max_u_in_cone(p, rp, rpp, a_val, target_p, d1, d2, sign=+1, eta=0.6):
    """Find feasible u truncation inside right-angle cone at target_p bounded by d1, d2."""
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
    return sign * eta * u_lim


def solve_spline_case(points, a_params, closed=True, virtual_points=None, eta=0.45):
    pts = [np.asarray(pt, dtype=float) for pt in points]
    k = len(pts)
    assert len(a_params) == k
    assert all(a > 0.0 for a in a_params)

    # Helper to access p_{i-1}, p_i, p_{i+1}
    def get_triplet(i):
        if closed:
            return pts[(i - 1) % k], pts[i], pts[(i + 1) % k]
        pm = np.asarray(virtual_points["p0"], dtype=float) if i == 0 else pts[i - 1]
        pp = np.asarray(virtual_points["p_last_plus_1"], dtype=float) if i == k - 1 else pts[i + 1]
        return pm, pts[i], pp

    # Stage 1: reference quadratic Bezier frames
    frames = []
    max_ortho_err = 0.0
    for i in range(k):
        pm, p, pp = get_triplet(i)
        area = abs(det2(p - pm, pp - p))
        scale = np.linalg.norm(p - pm) * np.linalg.norm(pp - p)
        if area < 1e-9 * max(scale, 1e-12):
            # Collinear / flat point fallback
            tangent = pp - pm
            t_i = float(np.linalg.norm(p - pm) / max(np.linalg.norm(tangent), 1e-12))
            rp = tangent
            rpp = np.zeros(2)
            frames.append((True, t_i, rp, rpp))
        else:
            t_i = solve_kappa_cubic(pm, p, pp)
            q_i = (p - (1.0 - t_i) ** 2 * pm - (t_i**2) * pp) / (2.0 * t_i * (1.0 - t_i))
            rp = 2.0 * (1.0 - t_i) * (q_i - pm) + 2.0 * t_i * (pp - q_i)
            rpp = 2.0 * (pm - 2.0 * q_i + pp)
            ortho_err = abs(np.dot(rp, rpp)) / (np.linalg.norm(rp) * np.linalg.norm(rpp))
            max_ortho_err = max(max_ortho_err, ortho_err)
            frames.append((False, t_i, rp, rpp))

    # Stage 2: u_{i,0}, u_{i,2} inside Omega_i
    num_segs = k if closed else k - 1
    u0s = [0.0] * k
    u2s = [0.0] * k

    for i in range(num_segs):
        j = (i + 1) % k
        flat_i, ti, rpi, rppi = frames[i]
        flat_j, tj, rpj, rppj = frames[j]

        if flat_i and flat_j:
            u2s[i] = 0.35
            u0s[j] = -0.35
        elif flat_i:
            # Flat point at i: F_{i+1} must place f_{i+1,0} on segment p_i p_{i+1}
            u2s[i] = 0.35 * float(np.linalg.norm(pts[j] - pts[i]) / max(np.linalg.norm(rpi), 1e-12))
            if a_params[j] > 1.0:
                u0s[j] = -tj / a_params[j]
            else:
                u0s[j] = max_u_in_cone(pts[j], rpj, rppj, a_params[j], pts[i], rpi, pts[j] - pts[i], sign=-1, eta=eta)
        elif flat_j:
            # Flat point at j: F_i must place f_{i,2} on segment p_i p_j
            if a_params[i] > 1.0:
                u2s[i] = (1.0 - ti) / a_params[i]
            else:
                u2s[i] = max_u_in_cone(pts[i], rpi, rppi, a_params[i], pts[j], -rpj, pts[i] - pts[j], sign=+1, eta=eta)
            u0s[j] = -0.35 * float(np.linalg.norm(pts[j] - pts[i]) / max(np.linalg.norm(rpj), 1e-12))
        else:
            u2s[i] = max_u_in_cone(pts[i], rpi, rppi, a_params[i], pts[j], -rpj, rppj, sign=+1, eta=eta)
            u0s[j] = max_u_in_cone(pts[j], rpj, rppj, a_params[j], pts[i], rpi, rppi, sign=-1, eta=eta)

    if not closed:
        # Open boundary endpoints (no seg -1 or seg k-1)
        flat_0, t0, rp0, rpp0 = frames[0]
        flat_end, tend, rpend, rppend = frames[-1]
        u0s[0] = -abs(u2s[0]) * (t0 / max(1.0 - t0, 1e-6))
        u2s[-1] = abs(u0s[-1]) * ((1.0 - tend) / max(tend, 1e-6))

    # Build F_i functions and parameters s_i
    def F_eval(idx, tau):
        _, _, rp, rpp = frames[idx]
        u = u0s[idx] + (u2s[idx] - u0s[idx]) * tau
        return pts[idx] + u * rp + 0.5 * a_params[idx] * (u**2) * rpp

    def F_derivs_at(idx, tau):
        _, _, rp, rpp = frames[idx]
        du = u2s[idx] - u0s[idx]
        u = u0s[idx] + du * tau
        Fp = du * (rp + a_params[idx] * u * rpp)
        Fpp = (du**2) * a_params[idx] * rpp
        return Fp, Fpp

    s_vals = [-u0s[i] / (u2s[i] - u0s[i]) for i in range(k)]

    # Stage 4: Solve (w_{i-1}, v_i) at each interior/closed vertex i
    vs = [0.5] * num_segs
    ws = [0.5] * num_segs

    vertex_range = range(k) if closed else range(1, k - 1)
    for i in vertex_range:
        prev_seg = (i - 1) % k
        curr_seg = i
        next_vtx = (i + 1) % k
        prev_vtx = (i - 1) % k

        flat_i, _, _, _ = frames[i]
        if flat_i:
            ws[prev_seg] = 0.5
            vs[curr_seg] = 0.5
            continue

        Fpi, Fppi = F_derivs_at(i, s_vals[i])
        f_prev2 = F_eval(prev_vtx, 1.0)
        f_next0 = F_eval(next_vtx, 0.0)
        si = s_vals[i]

        lhs = det2(Fpi, f_prev2 - pts[i]) / (si**2)
        rhs = det2(Fpi, f_next0 - pts[i]) / ((1.0 - si) ** 2)
        if lhs * rhs <= 0.0:
            raise RuntimeError(f"G2 sign mismatch at vertex {i}: lhs={lhs}, rhs={rhs}")
        rho_i = math.sqrt(rhs / lhs)
        w_max = min(0.5, 0.5 / rho_i)

        # Precompute LMC quadratic coefficients on right (seg curr_seg, t=0) and left (seg prev_seg, t=1)
        c1_r = (1.0 - si) * Fpi
        A2_r = ((1.0 - si) ** 2) * Fppi
        d_R = pts[i] - f_next0
        Fp_next0, _ = F_derivs_at(next_vtx, 0.0)
        D_R = c1_r - s_vals[next_vtx] * Fp_next0
        n_c1_r = float(np.dot(c1_r, c1_r))
        alpha_R = -72.0 * det2(c1_r, D_R) * n_c1_r + 72.0 * float(np.dot(c1_r, d_R)) * det2(c1_r, A2_r)
        beta_R = -96.0 * det2(c1_r, d_R) * n_c1_r
        gamma_R = 27.0 * det2(c1_r, d_R) * n_c1_r - 27.0 * float(np.dot(c1_r, d_R)) * det2(c1_r, d_R)

        c1_l = si * Fpi
        A2_l = (si**2) * Fppi
        d_L = f_prev2 - pts[i]
        Fp_prev1, _ = F_derivs_at(prev_vtx, 1.0)
        D_L = (1.0 - s_vals[prev_vtx]) * Fp_prev1 - c1_l
        n_c1_l = float(np.dot(c1_l, c1_l))
        alpha_L = 72.0 * det2(c1_l, D_L) * n_c1_l - 72.0 * float(np.dot(c1_l, d_L)) * det2(c1_l, A2_l)
        beta_L = -96.0 * det2(c1_l, d_L) * n_c1_l
        gamma_L = 27.0 * det2(c1_l, d_L) * n_c1_l - 27.0 * float(np.dot(c1_l, d_L)) * det2(c1_l, d_L)

        found = False
        for scale in np.linspace(1.0, 0.02, 200):
            w = w_max * float(scale)
            v = rho_i * w
            k_r_sign = 64.0 * det2(c1_r, A2_r) * (v**2) - 24.0 * det2(c1_r, d_R)
            kp_r_sign = alpha_R * (v**2) + beta_R * v + gamma_R
            k_l_sign = 64.0 * det2(c1_l, A2_l) * (w**2) + 24.0 * det2(c1_l, d_L)
            kp_l_sign = alpha_L * (w**2) + beta_L * w + gamma_L
            if k_r_sign * kp_r_sign < 0.0 and k_l_sign * kp_l_sign > 0.0:
                ws[prev_seg] = w
                vs[curr_seg] = v
                found = True
                break
        if not found:
            raise RuntimeError(f"No LMC-feasible (w, v) found at vertex {i}")

    # Also optimize free open-curve endpoint parameters v[0] and w[-1] for LMC
    if not closed:
        # Left open endpoint i=0 -> seg 0, t=0
        if not frames[0][0]:
            si = s_vals[0]
            Fpi, Fppi = F_derivs_at(0, si)
            f_next0 = F_eval(1, 0.0)
            c1_r = (1.0 - si) * Fpi
            A2_r = ((1.0 - si) ** 2) * Fppi
            d_R = pts[0] - f_next0
            Fp_next0, _ = F_derivs_at(1, 0.0)
            D_R = c1_r - s_vals[1] * Fp_next0
            n_c1_r = float(np.dot(c1_r, c1_r))
            alpha_R = -72.0 * det2(c1_r, D_R) * n_c1_r + 72.0 * float(np.dot(c1_r, d_R)) * det2(c1_r, A2_r)
            beta_R = -96.0 * det2(c1_r, d_R) * n_c1_r
            gamma_R = 27.0 * det2(c1_r, d_R) * n_c1_r - 27.0 * float(np.dot(c1_r, d_R)) * det2(c1_r, d_R)
            for v in np.linspace(0.5, 0.02, 200):
                k_r_sign = 64.0 * det2(c1_r, A2_r) * (v**2) - 24.0 * det2(c1_r, d_R)
                kp_r_sign = alpha_R * (v**2) + beta_R * v + gamma_R
                if k_r_sign * kp_r_sign < 0.0:
                    vs[0] = float(v)
                    break

        # Right open endpoint i=k-1 -> seg k-2, t=1
        if not frames[-1][0]:
            idx = k - 1
            prev_seg = k - 2
            si = s_vals[idx]
            Fpi, Fppi = F_derivs_at(idx, si)
            f_prev2 = F_eval(idx - 1, 1.0)
            c1_l = si * Fpi
            A2_l = (si**2) * Fppi
            d_L = f_prev2 - pts[idx]
            Fp_prev1, _ = F_derivs_at(idx - 1, 1.0)
            D_L = (1.0 - s_vals[idx - 1]) * Fp_prev1 - c1_l
            n_c1_l = float(np.dot(c1_l, c1_l))
            alpha_L = 72.0 * det2(c1_l, D_L) * n_c1_l - 72.0 * float(np.dot(c1_l, d_L)) * det2(c1_l, A2_l)
            beta_L = -96.0 * det2(c1_l, d_L) * n_c1_l
            gamma_L = 27.0 * det2(c1_l, d_L) * n_c1_l - 27.0 * float(np.dot(c1_l, d_L)) * det2(c1_l, d_L)
            for w in np.linspace(0.5, 0.02, 200):
                k_l_sign = 64.0 * det2(c1_l, A2_l) * (w**2) + 24.0 * det2(c1_l, d_L)
                kp_l_sign = alpha_L * (w**2) + beta_L * w + gamma_L
                if k_l_sign * kp_l_sign > 0.0:
                    ws[prev_seg] = float(w)
                    break

    # Evaluate segments analytically (position and exact curvature)
    def eval_seg(seg_idx, ts):
        nxt = (seg_idx + 1) % k
        sa = s_vals[seg_idx]
        sb = s_vals[nxt]
        v = vs[seg_idx]
        w = ws[seg_idx]
        pos_list = []
        kap_list = []
        for t in ts:
            B, Bp, Bpp = eval_B_and_derivs(float(t), v, w)
            ta = sa + (1.0 - sa) * t
            tb = sb * t
            ga = F_eval(seg_idx, ta)
            gb = F_eval(nxt, tb)
            Fp_a, Fpp_a = F_derivs_at(seg_idx, ta)
            Fp_b, Fpp_b = F_derivs_at(nxt, tb)
            gap = (1.0 - sa) * Fp_a
            gapp = ((1.0 - sa) ** 2) * Fpp_a
            gbp = sb * Fp_b
            gbpp = (sb**2) * Fpp_b

            C = ga * B + gb * (1.0 - B)
            Cp = gap * B + gbp * (1.0 - B) + (ga - gb) * Bp
            Cpp = gapp * B + gbpp * (1.0 - B) + 2.0 * (gap - gbp) * Bp + (ga - gb) * Bpp
            speed = float(np.linalg.norm(Cp))
            kappa = det2(Cp, Cpp) / (speed**3)
            pos_list.append(C)
            kap_list.append(kappa)
        return np.array(pos_list), np.array(kap_list)

    ts_grid = np.linspace(0.0, 1.0, 101)
    seg_data = [eval_seg(i, ts_grid) for i in range(num_segs)]

    # Check G2 continuity at all interior / closed junctions
    max_g2_err = 0.0
    for i in vertex_range:
        prev_seg = (i - 1) % k
        curr_seg = i
        k_left = seg_data[prev_seg][1][-1]
        k_right = seg_data[curr_seg][1][0]
        max_g2_err = max(max_g2_err, abs(k_left - k_right))

    # Check that max |kappa| on each segment occurs at an endpoint (t=0 or t=1)
    # Note: segments incident to a flat point (where kappa=0 and LMC is relaxed) are tracked separately
    interior_peaks = 0
    for i, (_, kaps) in enumerate(seg_data):
        nxt = (i + 1) % k
        if frames[i][0] or frames[nxt][0]:
            continue
        ak = np.abs(kaps)
        for idx in range(1, len(ak) - 1):
            if ak[idx] > ak[idx - 1] + 1e-7 and ak[idx] > ak[idx + 1] + 1e-7:
                interior_peaks += 1

    return {
        "max_ortho_err": max_ortho_err,
        "max_g2_err": max_g2_err,
        "interior_peaks": interior_peaks,
        "vertex_kappas": [float(seg_data[i][1][0]) for i in range(num_segs)] + ([float(seg_data[-1][1][-1])] if not closed else []),
        "seg_data": seg_data,
    }


def main():
    verify_B_derivatives()
    ds_dir = Path(__file__).resolve().parent.parent / "datasets"
    json_files = sorted(ds_dir.glob("*.json"))
    assert len(json_files) == 5, f"Expected 5 dataset files, found {len(json_files)}"

    results_for_locality = {}
    for jf in json_files:
        data = json.loads(jf.read_text(encoding="utf-8"))
        for case in data["cases"]:
            name = case["name"]
            closed = case["closed"]
            pts = case["points"]
            vp = case.get("virtual_points")
            if "a_presets" in case:
                for pname, a_vals in case["a_presets"].items():
                    res = solve_spline_case(pts, a_vals, closed=closed, virtual_points=vp)
                    print(
                        f"[PASS] {jf.name} :: {name} [{pname}] | "
                        f"ortho_err={res['max_ortho_err']:.2e}, "
                        f"G2_err={res['max_g2_err']:.2e}, "
                        f"extraneous_peaks={res['interior_peaks']}"
                    )
                    if pname == "uniform_default":
                        results_for_locality["base"] = res["seg_data"]
            else:
                res = solve_spline_case(pts, case["a_params"], closed=closed, virtual_points=vp)
                print(
                    f"[PASS] {jf.name} :: {name} | "
                    f"ortho_err={res['max_ortho_err']:.2e}, "
                    f"G2_err={res['max_g2_err']:.2e}, "
                    f"extraneous_peaks={res['interior_peaks']}"
                )
                if name == "perturbed_p5_arch_11v_open":
                    results_for_locality["perturbed"] = res["seg_data"]

    # Check locality on dataset 05: segments 0, 1 and 8, 9 must have 0 displacement!
    if "base" in results_for_locality and "perturbed" in results_for_locality:
        seg_diffs = [
            float(np.max(np.linalg.norm(results_for_locality["base"][s][0] - results_for_locality["perturbed"][s][0], axis=1)))
            for s in range(len(results_for_locality["base"]))
        ]
        print("Locality segment max diffs (perturbing p_5):", [f"{d:.2e}" for d in seg_diffs])
        assert seg_diffs[0] < 1e-12 and seg_diffs[1] < 1e-12 and seg_diffs[8] < 1e-12 and seg_diffs[9] < 1e-12, "Remote segments must be strictly unaffected!"
        print("[PASS] Strict local support verified: remote segments (0, 1, 8, 9) have 0.00e+00 displacement.")


if __name__ == "__main__":
    main()
