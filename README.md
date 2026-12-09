# 计算机图形学论文复现：G² Interpolating Spline with Local Maximum Curvature（SIGGRAPH Asia 2025）

- **原论文**：Bowen Jiang, Renjie Chen (USTC), *"G² Interpolating Spline with Local Maximum Curvature"*, *ACM Transactions on Graphics (SIGGRAPH Asia 2025)*, Vol. 44, No. 6, Article 229, Dec 2025. DOI: `10.1145/3763316`
- **官方代码仓库参考**：`https://github.com/bwejiang/G2LMCspline`

## 团队 4 人分工与当前完成情况

1. **论文研读、曲线基础（B 样条、曲率）、PPT 背景**（成员 1）
2. **算法推导、公式整理、测试控制点数据集**（成员 2 —— **已完成**）
3. **编码实现：求解、曲线绘制**（成员 3 —— 可直接基于本仓库交付物实现）
4. **对比实验：和普通 B 样条对比曲率，结果图、报告分析**（成员 4 —— 可直接读取本仓库数据集与对比基准）

## 目录结构（第 2 项工作产出）

- [docs/algorithm_derivation.md](file:///C:/Users/emmm/Desktop/计算机图形学论文复现/docs/algorithm_derivation.md)：完整数学推导与公式整理（含 $\mathbf{r}_i$ 三次方程、$\tilde{\mathbf{F}}_i(u,a_i)$ 与凸四边形可行域 $\Omega_i$、四次 Bézier 混合函数 $B_{v,w}(t)$ 端点导数、$G^2$ 线性约束与 LMC 二次不等式、开曲线/平点退化策略、第 3 项实现伪代码及第 4 项 B 样条对比指标）。
- [datasets/](file:///C:/Users/emmm/Desktop/计算机图形学论文复现/datasets/README.md)：5 组标准化测试控制点数据集（JSON 格式），涵盖正八边形/椭圆、星形凹凸轮廓、S 型开曲线与共线平点退化、长短边悬殊 CAD/凸轮轮廓、曲率参数 $a_i$ 调控与单点局部扰动对照。
- [scripts/verify_math_and_datasets.py](file:///C:/Users/emmm/Desktop/计算机图形学论文复现/scripts/verify_math_and_datasets.py)：公式与数据集数值验证脚本（验证所有 5 组数据集的 $G^2$ 连续性误差、局部最大曲率与紧支集局部支撑性）。

## 快速验证

```bash
python scripts/verify_math_and_datasets.py
```
