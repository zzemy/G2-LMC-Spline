# 测试控制点数据集说明

本目录包含 5 组标准化的二维控制点数据集（JSON 格式），用于求解器功能验证及与普通三次 B 样条的曲率对比实验。

## 数据集清单

| 文件 | 几何形状 | 拓扑类型 | 主要验证目标 |
| :--- | :--- | :--- | :--- |
| [01_octagon_closed.json](01_octagon_closed.json) | 正八边形与非均匀椭圆 | 闭合 | 对称性、等峰值曲率重现、非等距 G² 衔接 |
| [02_star_closed.json](02_star_closed.json) | 4 角 / 5 角星形轮廓 | 闭合 | 凹凸交替、正负曲率切换、尖端峰值对齐 |
| [03_s_curve_open.json](03_s_curve_open.json) | S 型曲线与共线平点 | 开放 | 虚拟端点边界、拐点过渡、平点零曲率退化 |
| [04_cad_cam_nonuniform.json](04_cad_cam_nonuniform.json) | 1:8 非均匀 CAD 支架与凸轮 | 开放 / 闭合 | 长短边悬殊抗过冲、基圆平缓无波纹对比 |
| [05_curvature_tuning_and_locality.json](05_curvature_tuning_and_locality.json) | 11 点拱形参数预设与扰动 | 开放 | `a_i` 尖锐度调节与紧支集局部支撑验证 |

## JSON 字段说明

每个文件包含 `dataset_id`、`title`、`purpose` 与 `cases` 数组；每个 `case` 字段如下：

- `name` (`str`)：用例名称。
- `closed` (`bool`)：`true` 为闭合曲线（索引循环），`false` 为开放曲线。
- `points` (`list[[x, y]]`)：有序控制点列表 `p_1, ..., p_k`。
- `virtual_points` (`object`，开放曲线可选)：推荐虚拟控制点 `p0` 与 `p_last_plus_1`。
- `a_params` (`list[float]`) 或 `a_presets` (`dict[str, list[float]]`)：各控制点曲率调节参数 `a_i > 0`。
- `flat_indices` / `perturbed_index`（可选）：共线平点或扰动点的 0-based 索引。

## 验证命令

在仓库根目录执行：

```bash
python scripts/verify_math_and_datasets.py
```
