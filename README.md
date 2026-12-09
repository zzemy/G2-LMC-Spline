# G² Interpolating Spline with Local Maximum Curvature（论文复现）

[中文](README.md) | [English](README_EN.md)

本仓库为 SIGGRAPH Asia 2025 论文的课程复现项目：

> **G² Interpolating Spline with Local Maximum Curvature**  
> Bowen Jiang, Renjie Chen (中国科学技术大学)  
> *ACM Transactions on Graphics* (SIGGRAPH Asia 2025), Vol. 44, No. 6, Article 229, Dec. 2025.  
> DOI: `10.1145/3763316` | 官方参考实现：[`bwejiang/G2LMCspline`](https://github.com/bwejiang/G2LMCspline)

---

## 简介

本项目复现一种无需全局优化的 **G² 连续插值样条**构造方法，使曲线的局部曲率极大值严格落在给定控制点上。算法通过四次 Bézier 混合函数对相邻局部二次 Bézier 插值函数进行混合，具备以下特性：

- **精确插值与 G² 连续**：严格经过全部输入控制点，连接处切向与曲率连续；
- **局部最大曲率（LMC）**：绝对曲率峰值位置严格对齐控制点，无多余波纹；
- **曲率参数可控**：通过单点参数 `a_i > 0` 独立调节控制点处尖锐度；
- **紧支集与局部求解**：仅依赖局部三邻域闭式/低次方程求解，修改单点不影响远端曲线段；
- **无尖点与无自交**：由凸四边形可行域保证单段无尖点、无自交且相邻段互不相交。

---

## 仓库结构

```text
.
├── README.md                                  # 项目说明（中文）
├── README_EN.md                               # 项目说明（English）
├── docs/
│   └── algorithm_derivation.md                # 算法推导、公式整理与实现伪代码
├── datasets/
│   ├── README.md                              # 测试控制点数据集说明
│   ├── 01_octagon_closed.json                 # 正八边形与非均匀椭圆（闭合）
│   ├── 02_star_closed.json                    # 4 角 / 5 角星形凹凸轮廓（闭合）
│   ├── 03_s_curve_open.json                   # S 型曲线与共线平点退化（开放）
│   ├── 04_cad_cam_nonuniform.json             # 1:8 非均匀 CAD 支架与机械凸轮
│   └── 05_curvature_tuning_and_locality.json  # 参数调节预设与单点局部扰动对照
└── scripts/
    └── verify_math_and_datasets.py            # 公式与全部数据集数值验证脚本
```

---

## 快速开始

### 环境依赖

- Python 3.8+
- `numpy`

### 运行数值验证

```bash
python scripts/verify_math_and_datasets.py
```

脚本会对 5 组数据集共 13 个测试用例自动验证：
- 参考二次曲线正交性误差 `<= 5.24e-14`；
- 连接处 G² 曲率连续误差 `<= 1.82e-12`；
- 非平点相邻段内部多余曲率极值数量为 `0`；
- 单点扰动时远端曲线段位移严格为 `0`。

---

## 文档与数据集

- **算法推导与编码规范**：[docs/algorithm_derivation.md](docs/algorithm_derivation.md)
- **测试控制点数据集说明**：[datasets/README.md](datasets/README.md)

---

## 团队分工

| 分工模块 | 任务内容 | 当前状态 |
| :--- | :--- | :--- |
| 1. 论文研读与基础 | 论文精读、B 样条与曲率基础、汇报 PPT 背景 | 待完成 |
| 2. 推导与数据集 | 算法推导、公式整理、测试控制点数据集与数值校验 | 已完成 |
| 3. 编码实现 | 样条求解器编码与曲线绘制 | 可基于文档与数据集开展 |
| 4. 对比实验 | 与普通三次 B 样条对比曲率、结果图与实验分析 | 可基于数据集与指标开展 |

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
