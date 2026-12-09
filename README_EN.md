# G² Interpolating Spline with Local Maximum Curvature

[中文](README.md) | [English](README_EN.md)

Course reproduction repository for the SIGGRAPH Asia 2025 paper:

> **G² Interpolating Spline with Local Maximum Curvature**  
> Bowen Jiang, Renjie Chen (University of Science and Technology of China)  
> *ACM Transactions on Graphics* (SIGGRAPH Asia 2025), Vol. 44, No. 6, Article 229, Dec. 2025.  
> DOI: `10.1145/3763316` | Official Reference: [`bwejiang/G2LMCspline`](https://github.com/bwejiang/G2LMCspline)

---

## Overview

This project reproduces an optimization-free **G²-continuous interpolating spline** whose local curvature maxima occur strictly at the input control points. Each curve segment blends two local quadratic Bézier interpolants via a quartic Bézier blending function, achieving:

- **Exact interpolation & G² continuity** across all joints;
- **Local Maximum Curvature (LMC)** aligned strictly at control points;
- **Per-point curvature control** (`a_i > 0`) for smooth-to-sharp tuning;
- **Compact local support** without global linear/nonlinear solves;
- **Cusp-free and intersection-free** geometry guaranteed by convex feasible regions.

---

## Repository Structure

```text
.
├── README.md                                  # Documentation (Chinese)
├── README_EN.md                               # Documentation (English)
├── docs/
│   └── algorithm_derivation.md                # Mathematical derivation, pseudocode, and metrics
├── datasets/
│   ├── README.md                              # Dataset specification
│   ├── 01_octagon_closed.json                 # Regular octagon & non-uniform ellipse (closed)
│   ├── 02_star_closed.json                    # 4-pointed & 5-pointed stars (closed)
│   ├── 03_s_curve_open.json                   # Smooth S-curve & collinear flat-point case (open)
│   ├── 04_cad_cam_nonuniform.json             # 1:8 non-uniform CAD bracket & cam lobe
│   └── 05_curvature_tuning_and_locality.json  # Curvature presets & single-point perturbation
└── scripts/
    └── verify_math_and_datasets.py            # Numerical verification of formulas and all datasets
```

---

## Quick Start

```bash
python scripts/verify_math_and_datasets.py
```

All 13 test cases across the 5 datasets pass with orthogonality error `<= 5.24e-14`, G² continuity error `<= 1.82e-12`, zero extraneous interior curvature peaks on non-flat segments, and exact zero displacement on remote segments under single-point perturbation.

---

## Team Division

| Module | Scope | Status |
| :--- | :--- | :--- |
| 1. Background & Theory | Paper study, B-spline & curvature fundamentals, slides | Planned |
| 2. Math & Datasets | Algorithm derivation, formula summary, test datasets & verifier | Completed |
| 3. Solver & Renderer | Python solver implementation and curve visualization | Ready |
| 4. Benchmark & Analysis | Curvature comparison vs. cubic B-spline, plots & report | Ready |
