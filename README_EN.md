# G² Interpolating Spline with Local Maximum Curvature

[中文](README.md) | [English](README_EN.md)

Course reproduction repository for the SIGGRAPH Asia 2025 paper:

> **G² Interpolating Spline with Local Maximum Curvature**  
> Bowen Jiang, Renjie Chen (University of Science and Technology of China)  
> *ACM Transactions on Graphics* (SIGGRAPH Asia 2025), Vol. 44, No. 6, Article 229, Dec. 2025.  
> DOI: `10.1145/3763316` | Official Reference: [`bwejiang/G2LMCspline`](https://github.com/bwejiang/G2LMCspline)

---

## Overview

This repository implements an optimization-free **G²-continuous interpolating spline** whose local curvature maxima occur strictly at the input control points, together with a quantitative benchmark against ordinary C² cubic B-spline interpolation.

- **Exact interpolation & G² continuity** across all segment junctions;
- **Local Maximum Curvature (LMC)** aligned strictly at control points;
- **Per-point curvature parameter** (`a_i > 0`) for smooth-to-sharp tuning;
- **Compact local support** with zero global linear/nonlinear solves;
- **Cusp-free and intersection-free** geometry guaranteed by convex feasible regions.

---

## Repository Structure

```text
.
├── README.md                                  # Documentation (Chinese)
├── README_EN.md                               # Documentation (English)
├── requirements.txt                           # Python dependencies
├── docs/
│   ├── algorithm_derivation.md                # Mathematical derivation and formulas
│   └── experiment_report.md                   # Benchmark report vs. cubic B-spline
├── src/
│   ├── __init__.py
│   ├── g2_lmc_spline.py                       # G2-LMC spline solver
│   ├── cubic_bspline.py                       # C2 cubic B-spline interpolation baseline
│   ├── metrics.py                             # Curvature alignment & continuity metrics
│   └── visualize.py                           # Curve & curvature comb plotting utility
├── datasets/
│   ├── README.md                              # Dataset specification
│   └── 01..05_*.json                          # 5 standardized test control-point datasets
├── scripts/
│   ├── verify_math_and_datasets.py            # Numerical formula & dataset verifier
│   └── run_experiments.py                     # Full benchmark & 5-figure generator
├── tests/
│   └── test_splines.py                        # Unit test suite
└── results/
    ├── benchmark_summary.json / .csv          # 33 quantitative comparison runs
    ├── locality_summary.json                  # Per-segment perturbation displacements
    └── fig1_*.png ~ fig5_*.png                # High-resolution comparison figures
```

---

## Quick Start

```bash
pip install -r requirements.txt
python -m unittest discover -s tests -v
python scripts/verify_math_and_datasets.py
python scripts/run_experiments.py
```

---

## Team Division

| Module | Scope | Status |
| :--- | :--- | :--- |
| 1. Background & Theory | Paper study, B-spline & curvature fundamentals, slides | Planned |
| 2. Math & Datasets | Algorithm derivation, formula summary, test datasets | Completed |
| 3. Solver & Renderer | Python solver implementation and curvature comb visualization | Completed |
| 4. Benchmark & Analysis | Curvature comparison vs. cubic B-spline, plots & report | Completed |
