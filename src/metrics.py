"""Shared curvature-peak and alignment metrics for spline comparison."""

from __future__ import annotations

from typing import Dict, List, Optional, Sequence
import numpy as np


def compute_curvature_metrics(
    sampled: Dict[str, np.ndarray],
    closed: bool,
    flat_mask: Optional[Sequence[bool]] = None,
) -> Dict[str, float]:
    """
    Compute G2 continuity error, extraneous interior curvature extrema count,
    and normalized arc-length peak-to-control-point alignment errors.
    """
    seg_kap: List[np.ndarray] = sampled["segment_curvatures"]
    num_segs = len(seg_kap)
    k = num_segs if closed else num_segs + 1

    g2_err = 0.0
    joint_range = range(k) if closed else range(1, k - 1)
    for i in joint_range:
        prev_seg = (i - 1) % num_segs
        g2_err = max(g2_err, abs(float(seg_kap[prev_seg][-1]) - float(seg_kap[i][0])))

    extraneous_peaks = 0
    for i, kaps in enumerate(seg_kap):
        if flat_mask is not None:
            nxt = (i + 1) % k
            if flat_mask[i] or flat_mask[nxt]:
                continue
        ak = np.abs(kaps)
        for idx in range(1, len(ak) - 1):
            if ak[idx] > ak[idx - 1] + 1e-7 and ak[idx] > ak[idx + 1] + 1e-7:
                extraneous_peaks += 1

    s = sampled["arc_lengths"]
    ak_all = np.abs(sampled["curvatures"])
    total_len = float(s[-1]) if s[-1] > 0.0 else 1.0
    joint_s = s[sampled["joint_indices"]]

    align_errs: List[float] = []
    n_pts = len(ak_all)
    samples_per_seg = len(seg_kap[0]) if num_segs > 0 else 1

    for idx in range(n_pts):
        if closed and idx == n_pts - 1:
            continue
        prev_i = (idx - 1) % (n_pts - 1) if closed else max(idx - 1, 0)
        next_i = (idx + 1) % (n_pts - 1) if closed else min(idx + 1, n_pts - 1)
        if idx == 0 and not closed:
            is_peak = ak_all[0] > ak_all[1] + 1e-7
        elif idx == n_pts - 1 and not closed:
            is_peak = ak_all[-1] > ak_all[-2] + 1e-7
        else:
            is_peak = ak_all[idx] > ak_all[prev_i] + 1e-7 and ak_all[idx] > ak_all[next_i] + 1e-7

        if not is_peak:
            continue

        seg_idx = min(idx // max(samples_per_seg - 1, 1), num_segs - 1)
        if flat_mask is not None:
            nxt = (seg_idx + 1) % k
            if flat_mask[seg_idx] or flat_mask[nxt]:
                continue

        dists = np.abs(joint_s - s[idx])
        if closed:
            dists = np.minimum(dists, total_len - dists)
        min_d = float(np.min(dists)) / total_len
        align_errs.append(min_d)

    return {
        "max_g2_err": g2_err,
        "extraneous_peaks": float(extraneous_peaks),
        "num_peaks": float(len(align_errs)),
        "mean_peak_align_err": float(np.mean(align_errs)) if align_errs else 0.0,
        "max_peak_align_err": float(np.max(align_errs)) if align_errs else 0.0,
        "max_abs_curvature": float(np.max(ak_all)),
    }
