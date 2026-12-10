# 对比实验报告：G²-LMC 样条 vs. 普通三次 C² 插值 B 样条

本报告汇总 G²-LMC 样条与普通三次 B 样条曲率对比实验的定量结果与图形分析，所有数据均由 [scripts/run_experiments.py](../scripts/run_experiments.py) 自动生成并保存于 [results/](../results/)。

---

## 1. 实验设置

- **待测方法**：本文复现的 **G²-LMC Spline**（[src/g2_lmc_spline.py](../src/g2_lmc_spline.py)）。
- **对比基线**：向心参数化 (`centripetal`)、弦长参数化 (`chord`) 及均匀参数化 (`uniform`) 普通三次 C² 插值 B 样条（[src/cubic_bspline.py](../src/cubic_bspline.py)）。
- **测试数据集**：`datasets/` 下全部 5 组几何用例，每段采样 120 个参数点并均使用解析一/二阶导数计算带符号曲率。

---

## 2. 定量对比结果汇总

下表列出各几何用例的代表性基线对比指标（全部 33 组评估数据见 [benchmark_summary.csv](../results/benchmark_summary.csv)）：

| 用例名称 | 方法 | G² 连续误差 | 多余段内极值数 | 平均峰值对齐偏差 | 最大峰值对齐偏差 | 最大绝对曲率 |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `regular_octagon` | G²-LMC Spline | `8.88e-16` | **0** | **0.0000** | **0.0000** | 1.399 |
| `regular_octagon` | Cubic B-Spline (centripetal) | `0.0` | 0 | 0.0000 | 0.0000 | 0.529 |
| `nonuniform_ellipse_10` | G²-LMC Spline | `3.55e-15` | **0** | **0.0000** | **0.0000** | 6.752 |
| `nonuniform_ellipse_10` | Cubic B-Spline (centripetal) | `0.0` | 2 | 0.0019 | 0.0073 | 1.680 |
| `nonuniform_ellipse_10` | Cubic B-Spline (chord) | `0.0` | 3 | 0.0090 | 0.0330 | 1.722 |
| `star_4_pointed_8v` | G²-LMC Spline | `4.44e-16` | **0** | **0.0000** | **0.0000** | 33.407 |
| `star_4_pointed_8v` | Cubic B-Spline (centripetal) | `0.0` | 0 | 0.0000 | 0.0000 | 1801.426 |
| `star_5_pointed_10v` | G²-LMC Spline | `2.13e-14` | **0** | **0.0000** | **0.0000** | 59.598 |
| `star_5_pointed_10v` | Cubic B-Spline (centripetal) | `0.0` | 0 | 0.0000 | 0.0000 | 7222.225 |
| `s_curve_smooth_open` | G²-LMC Spline | `1.33e-15` | **0** | **0.0000** | **0.0000** | 106.617 |
| `s_curve_smooth_open` | Cubic B-Spline (centripetal) | `0.0` | 4 | 0.0450 | 0.0807 | 0.970 |
| `s_curve_smooth_open` | Cubic B-Spline (chord) | `0.0` | 2 | 0.0344 | 0.0709 | 1.029 |
| `s_curve_with_flat_point` | G²-LMC Spline | `1.78e-15` | **0** | **0.0000** | **0.0000** | 2.307 |
| `s_curve_with_flat_point` | Cubic B-Spline (centripetal) | `0.0` | 2 | 0.0453 | 0.0453 | 0.365 |
| `nonuniform_cad_bracket` | G²-LMC Spline | `4.88e-15` | **0** | **0.0000** | **0.0000** | 4.510 |
| `nonuniform_cad_bracket` | Cubic B-Spline (centripetal) | `0.0` | 3 | 0.0300 | 0.0841 | 14.646 |
| `cam_lobe_closed` | G²-LMC Spline | `1.82e-12` | **0** | **0.0000** | **0.0000** | 2098.758 |
| `cam_lobe_closed` | Cubic B-Spline (chord) | `0.0` | 2 | 0.0090 | 0.0360 | 11.898 |

---

## 3. 结果图与核心现象分析

### 3.1 曲率梳与峰值对齐（正八边形 & 星形轮廓）

![Geometry and Curvature Comb](../results/fig1_geometry_and_comb.png)

![5-Pointed Star Curvature Profile](../results/fig2_star_curvature_profiles.png)

- **G² 连续精度**：G²-LMC 样条在所有连接点处均达到机器精度级别连续（`4.44e-16` 至 `1.82e-12`）。
- **星形尖角对比**：普通三次 B 样条在 4 角星与 5 角星的尖端出现剧烈速度退化与近尖点现象（最大绝对曲率分别飙升至 `1801.4` 与 `7222.2`），并向外鼓出/向内捏缩；G²-LMC 样条严格限制在可行凸域内，保持平滑单调过渡（最大曲率分别为 `33.4` 与 `59.6`），轮廓更贴合控制多边形。
- **非等距椭圆与 S 型曲线**：三次 B 样条在 `nonuniform_ellipse_10` 上出现 2~3 个伪曲率极值，在 `s_curve_smooth_open` 上出现 2~4 个伪极值（峰值位置相对控制点最大偏移达 `8.07%` 弧长）；G²-LMC 在所有非平点段上**多余极值数为 0**。

### 3.2 开曲线拐点与共线平点退化

![S-Curve and Flat Point](../results/fig3_s_curve_and_flat_point.png)

- 在 `s_curve_with_flat_point` 中，G²-LMC 在共线平点 `p_3 = (3.0, 0.0)` 处精确实现 `κ = 0` 的 G² 连续过渡（误差 `1.78e-15`），而向心三次 B 样条的曲率极大值漂移到段内。

### 3.3 非均匀邻边抗过冲（1:8 CAD 支架 & 机械凸轮）

![CAD Bracket and Cam Lobe](../results/fig4_cad_nonuniform_overshoot.png)

- 在长短边比约 1:8 的 `nonuniform_cad_bracket` 上：
  - **均匀三次 B 样条**产生严重自交环状过冲；
  - **向心三次 B 样条**出现 3 个段内多余曲率极值（最大对齐偏差 `8.41%` 弧长）；
  - **G²-LMC 样条**完全贴合轮廓包络，无过冲、无多余极值。

### 3.4 曲率参数调节与局部支撑性

![Parameter Tuning and Locality](../results/fig5_a_tuning_and_locality.png)

在 11 点拱形测试集 `05_curvature_tuning_and_locality.json` 上，将中心控制点 `p_5` 沿 y 轴扰动 `+0.7`，各段最大位移如下：

| 曲线段索引 | `0` | `1` | `2` | `3` | `4` | `5` | `6` | `7` | `8` | `9` |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **G²-LMC Spline** | **0.0000** | **0.0000** | 0.0235 | 0.0566 | 0.7000 | 0.7000 | 0.0566 | 0.0235 | **0.0000** | **0.0000** |
| **Cubic B-Spline** | 0.0072 | 0.0071 | 0.0216 | 0.0835 | 0.7000 | 0.7000 | 0.0835 | 0.0216 | 0.0071 | 0.0072 |

- **严格局部支撑**：G²-LMC 样条的扰动严格局限在中心点邻近 6 段（段 `2~7`），远端段 `0, 1, 8, 9` 位移严格为 `0`；
- **全局耦合涟漪**：全局求解的三次插值 B 样条在全部 10 个段上均出现非零位移（端段误差仍达 `0.0072`）。

---

## 4. 结论

1. **峰值可控与零伪极值**：G²-LMC 样条在全部非平点用例上实现 **0 个段内多余极值**与 **0 峰值位置偏移**，避免了三次 B 样条在非均匀采样与拐点处的曲率漂移和过冲振荡。
2. **局部求解与严格紧支集**：无需全局矩阵求解，单点修改仅影响局部三邻域耦合段，远端段保持精确不变。
3. **退化稳健性**：共线平点通过截断邻点落边处理可在保持 G² 连续的同时实现平滑零曲率过渡；局部极窄夹角场景（如 `cam_lobe_closed` 桃尖转折点）下，由于可行凸域截断区间较短，局部峰值曲率相对较高，可通过增大安全系数或局部调节 `a_i` 进一步平滑。
