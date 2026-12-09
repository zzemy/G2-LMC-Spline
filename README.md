# G² Interpolating Spline with Local Maximum Curvature

Course reproduction repository for the SIGGRAPH Asia 2025 paper:

> **G² Interpolating Spline with Local Maximum Curvature**  
> Bowen Jiang, Renjie Chen (University of Science and Technology of China)  
> *ACM Transactions on Graphics* (SIGGRAPH Asia 2025), Vol. 44, No. 6, Article 229, Dec. 2025.  
> DOI: `10.1145/3763316` | Official Reference: [`bwejiang/G2LMCspline`](https://github.com/bwejiang/G2LMCspline)

---

## Overview

This project reproduces a constructive, optimization-free **G²-continuous interpolating spline** whose local curvature maxima occur strictly at the input control points. Each curve segment blends two local quadratic Bézier interpolants using a parametric quartic Bézier blending function, yielding:

- **Exact control point interpolation** and **G² continuity** across all joints;
- **Local Maximum Curvature (LMC)** aligned strictly at control points;
- **Per-point curvature control** (`a_i > 0`) for smooth-to-sharp shape tuning;
- **Compact local support** without global linear/nonlinear solves;
- **Cusp-free and intersection-free** geometry guaranteed by convex feasible regions.

---

## Repository Structure

```text
.
├── README.md
├── docs/
│   └── algorithm_derivation.md          # Complete mathematical derivation, pseudocode, and comparison metrics
├── datasets/
│   ├── README.md                        # Dataset specification and usage guide
│   ├── 01_octagon_closed.json           # Regular octagon & non-uniform ellipse (closed)
│   ├── 02_star_closed.json              # 4-pointed & 5-pointed stars (closed, alternating curvature)
│   ├── 03_s_curve_open.json             # Smooth S-curve & collinear flat-point case (open)
│   ├── 04_cad_cam_nonuniform.json       # 1:8 non-uniform CAD bracket & cam lobe
│   └── 05_curvature_tuning_and_locality.json  # Curvature parameter presets & single-point perturbation
└── scripts/
    └── verify_math_and_datasets.py      # Numerical verification of formulas and all 5 datasets
```

---

## Quick Start

### Requirements

- Python 3.8+
- `numpy`

### Verify Formulas and Datasets

```bash
python scripts/verify_math_and_datasets.py
```

All 13 test cases across the 5 datasets are validated for:
- Reference quadratic orthogonality (`<r', r''> = 0`, error `<= 5.24e-14`);
- Joint G² curvature continuity (`|κ_left - κ_right| <= 1.82e-12`);
- Zero extraneous interior curvature peaks on non-flat segments;
- Strict zero displacement on remote segments under single-point perturbation.

---

## Documents & Datasets

- **Mathematical Derivation & Implementation Spec**: [docs/algorithm_derivation.md](docs/algorithm_derivation.md)
- **Test Control Point Datasets**: [datasets/README.md](datasets/README.md)

---

## Team Division

| Module | Scope | Status |
| :--- | :--- | :--- |
| 1. Background & Theory | Paper study, B-spline & curvature fundamentals, slides | Planned |
| 2. Math & Datasets | Algorithm derivation, formula summary, test datasets & verifier | Completed |
| 3. Solver & Renderer | Python solver implementation and curve visualization | Ready for implementation |
| 4. Benchmark & Analysis | Curvature comparison vs. cubic B-spline, plots & report | Ready for evaluation |

---

## Citation

```bibtex
@article{jiang2025g2,
  title     = {G2 Interpolating Spline with Local Maximum Curvature},
  author    = {Jiang, Bowen and Chen, Renjie},
  journal   = {ACM Transactions on Graphics (TOG)},
  volume    = {44},
  number    = {6},
  articleno = {229},
  year      = {2025},
  publisher = {ACM}
}
```
