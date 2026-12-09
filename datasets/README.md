# 测试控制点数据集说明（Datasets）

本目录包含 5 组面向《G² Interpolating Spline with Local Maximum Curvature》复现与 B 样条对比实验的标准化控制点数据集（JSON 格式），供**第 3 项（求解与绘制）**及**第 4 项（曲率对比实验）**直接读取使用。

## 数据集清单

| 文件名 | 测试场景 | 闭/开曲线 | 核心验证目标 |
| :--- | :--- | :--- | :--- |
| [01_octagon_closed.json](file:///C:/Users/emmm/Desktop/计算机图形学论文复现/datasets/01_octagon_closed.json) | 正八边形与非均匀椭圆 | 闭合 | 对称性、等峰值曲率重现、非等距椭圆 $G^2$ 衔接 |
| [02_star_closed.json](file:///C:/Users/emmm/Desktop/计算机图形学论文复现/datasets/02_star_closed.json) | 4 角 / 5 角星形轮廓 | 闭合 | 凹凸交替、正负曲率切换、尖端曲率峰值对齐 |
| [03_s_curve_open.json](file:///C:/Users/emmm/Desktop/计算机图形学论文复现/datasets/03_s_curve_open.json) | S 型曲线与平点退化 | 开放 | 虚拟控制点边界、拐点过渡、三点共线平点（$\kappa=0$） |
| [04_cad_cam_nonuniform.json](file:///C:/Users/emmm/Desktop/计算机图形学论文复现/datasets/04_cad_cam_nonuniform.json) | 非均匀 CAD 支架与机械凸轮 | 开放 / 闭合 | 长短边悬殊（1:8）抗过冲、基圆平缓无波纹对比 |
| [05_curvature_tuning_and_locality.json](file:///C:/Users/emmm/Desktop/计算机图形学论文复现/datasets/05_curvature_tuning_and_locality.json) | 参数调控与单点扰动 | 开放 | $a_i$ 调控尖锐度、单点修改仅影响局部相邻段的紧支性 |

## JSON 字段规范

每个 JSON 文件包含 `dataset_id`、`title`、`purpose` 与 `cases` 数组；每个 case 的字段如下：

- `name` (`str`): 用例标识。
- `closed` (`bool`): `true` 表示闭合曲线（首尾索引循环），`false` 表示开放曲线。
- `points` (`list[[x, y]]`): 有序控制点序列 $\mathbf{p}_1, \dots, \mathbf{p}_k$。
- `virtual_points` (`object`, 仅开放曲线可选): 提供推荐端点虚拟控制点 `p0` 与 `p_last_plus_1`（即 $\mathbf{p}_0, \mathbf{p}_{k+1}$）。
- `a_params` (`list[float]`) 或 `a_presets` (`dict[str, list[float]]`): 控制点处的曲率参数 $a_i > 0$。
- `flat_indices` / `perturbed_index` (可选元信息): 标明共线平点或局部扰动点的 0-based 索引，方便自动化校验与对比脚本统计。

## 一键数值校验

可运行验证脚本检查全部数据集的 JSON 格式以及全部数学公式的求解可行性与 $G^2$/LMC 精度：

```bash
python scripts/verify_math_and_datasets.py
```
