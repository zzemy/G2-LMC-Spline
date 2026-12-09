# Test Control Point Datasets

Standardized 2D control point datasets (JSON) for solver validation and curvature benchmarking against cubic B-spline interpolation.

## Dataset Summary

| File | Geometry | Topology | Primary Test Purpose |
| :--- | :--- | :--- | :--- |
| [01_octagon_closed.json](01_octagon_closed.json) | Regular octagon & ellipse | Closed | Symmetry, uniform curvature peaks, non-uniform G² continuity |
| [02_star_closed.json](02_star_closed.json) | 4-pointed & 5-pointed stars | Closed | Convex/concave alternation, sign-flipping curvature peaks |
| [03_s_curve_open.json](03_s_curve_open.json) | S-curve & collinear flat point | Open | Virtual endpoint handling, inflection, flat-point zero curvature |
| [04_cad_cam_nonuniform.json](04_cad_cam_nonuniform.json) | 1:8 CAD bracket & cam lobe | Open / Closed | Overshoot resistance on uneven edge lengths vs. cubic B-spline |
| [05_curvature_tuning_and_locality.json](05_curvature_tuning_and_locality.json) | 11-point arch presets & perturbation | Open | `a_i` sharpness tuning and strict local support verification |

## JSON Schema

Each dataset file contains `dataset_id`, `title`, `purpose`, and a `cases` array. Each case provides:

- `name` (`str`): Case identifier.
- `closed` (`bool`): `true` for closed loops (cyclic indexing), `false` for open curves.
- `points` (`list[[x, y]]`): Ordered control points `p_1, ..., p_k`.
- `virtual_points` (`object`, optional for open curves): Recommended `p0` and `p_last_plus_1`.
- `a_params` (`list[float]`) or `a_presets` (`dict[str, list[float]]`): Per-point curvature scaling factors `a_i > 0`.
- `flat_indices` / `perturbed_index` (`optional`): 0-based indices for automated checks.

## Verification

Run from the repository root:

```bash
python scripts/verify_math_and_datasets.py
```
