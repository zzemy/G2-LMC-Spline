# G² Interpolating Spline with Local Maximum Curvature（论文复现）

[中文](README.md) | [English](README_EN.md)

本仓库为 SIGGRAPH Asia 2025 论文的课程复现项目：

> **G² Interpolating Spline with Local Maximum Curvature**  
> Bowen Jiang, Renjie Chen (中国科学技术大学)  
> *ACM Transactions on Graphics* (SIGGRAPH Asia 2025), Vol. 44, No. 6, Article 229, Dec. 2025.  
> DOI: `10.1145/3763316` | 官方参考实现：[`bwejiang/G2LMCspline`](https://github.com/bwejiang/G2LMCspline)

---

## 简介

本项目完整复现一种无需全局优化的 **G² 连续插值样条**构造方法，并提供与普通三次 C² 插值 B 样条的定量对比实验。曲线通过四次 Bézier 混合函数对局部二次 Bézier 插值函数进行混合，核心特性包括：

- **精确插值与 G² 连续**：严格经过全部控制点，连接处切向与曲率机器精度连续；
- **局部最大曲率（LMC）**：绝对曲率局部极大值严格落在控制点处，无多余段内波纹；
- **曲率参数可控**：通过单点参数 `a_i > 0` 局部调节尖锐程度；
- **紧支集与局部求解**：无全局矩阵求解，单点修改仅影响局部邻域段；
- **无尖点与无自交**：由凸四边形可行域保证轮廓贴合与段间不相交。

---

## 仓库结构

```text
.
├── README.md                                  # 项目说明（中文）
├── README_EN.md                               # 项目说明（English）
├── requirements.txt                           # Python 依赖列表
├── docs/
│   ├── algorithm_derivation.md                # 算法推导与闭式公式整理
│   └── experiment_report.md                   # B 样条对比实验定量分析报告
├── src/
│   ├── __init__.py
│   ├── g2_lmc_spline.py                       # G²-LMC 样条求解器实现
│   ├── cubic_bspline.py                       # 三次 C² 插值 B 样条基线实现
│   ├── metrics.py                             # 曲率极值对齐度与连续性指标
│   └── visualize.py                           # 曲线、曲率梳与曲率剖面绘制工具
├── datasets/
│   ├── README.md                              # 测试控制点数据集说明
│   ├── 01_octagon_closed.json                 # 正八边形与非均匀椭圆（闭合）
│   ├── 02_star_closed.json                    # 4 角 / 5 角星形凹凸轮廓（闭合）
│   ├── 03_s_curve_open.json                   # S 型曲线与共线平点退化（开放）
│   ├── 04_cad_cam_nonuniform.json             # 1:8 非均匀 CAD 支架与机械凸轮
│   └── 05_curvature_tuning_and_locality.json  # 参数调节预设与单点局部扰动对照
├── scripts/
│   ├── verify_math_and_datasets.py            # 公式与数据集数值校验脚本
│   └── run_experiments.py                     # 全量对比实验与结果图生成脚本
├── tests/
│   └── test_splines.py                        # 单元测试（求解器、退化、局部性、B 样条）
└── results/
    ├── benchmark_summary.json / .csv          # 33 组定量对比指标汇总
    ├── locality_summary.json                  # 单点扰动各段位移统计
    └── fig1_*.png ~ fig5_*.png                # 5 组高分辨率对比结果图
```

---

## 快速开始

### 1. 安装依赖

```bash
pip install -r requirements.txt
```

### 2. 运行单元测试与数值校验

```bash
python -m unittest discover -s tests -v
python scripts/verify_math_and_datasets.py
```

### 3. 运行单曲线绘制（含曲率梳）

```bash
python -m src.visualize --dataset datasets/02_star_closed.json --case star_4_pointed_8v --out results/preview.png
```

### 4. 一键复现全量 B 样条对比实验与图表

```bash
python scripts/run_experiments.py
```

---

## 文档与报告

- **算法推导与公式整理**：[docs/algorithm_derivation.md](docs/algorithm_derivation.md)
- **对比实验报告与结果分析**：[docs/experiment_report.md](docs/experiment_report.md)
- **测试控制点数据集说明**：[datasets/README.md](datasets/README.md)

---

## 团队分工

| 分工模块 | 任务内容 | 当前状态 |
| :--- | :--- | :--- |
| 1. 论文研读与基础 | 论文精读、B 样条与曲率基础、汇报 PPT 背景 | 待完成 |
| 2. 推导与数据集 | 算法推导、公式整理、测试控制点数据集 | 已完成 |
| 3. 编码实现 | 样条求解器、曲线及曲率梳绘制 | 已完成 |
| 4. 对比实验 | 与三次 B 样条对比曲率、结果图与实验分析报告 | 已完成 |

---

## 引用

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
