# 算法推导与公式整理：《G² Interpolating Spline with Local Maximum Curvature》（SIGGRAPH Asia 2025）

> **论文信息**：Bowen Jiang, Renjie Chen (University of Science and Technology of China), *"G² Interpolating Spline with Local Maximum Curvature"*, ACM Transactions on Graphics (SIGGRAPH Asia 2025), Vol. 44, No. 6, Article 229, Dec 2025. DOI: `10.1145/3763316`  
> **分工定位**：本文件为团队**第 2 项工作**的核心交付文档，为**第 3 项（编码求解与绘制）**与**第 4 项（与普通 B 样条曲率对比实验）**提供完整的数学推导、闭式公式、退化情况处理以及实现伪代码。

---

## 目录

1. [问题定义与全局符号表](#1-问题定义与全局符号表)
2. [平面曲线曲率与局部极大曲率（LMC）判据](#2-平面曲线曲率与局部极大曲率lmc判据)
3. [第一阶段：局部二次 Bézier 参考曲线 $\mathbf{r}_i(t)$ 与 $\kappa$ 极值三次方程](#3-第一阶段局部二次-bézier-参考曲线-mathbf_rit-与-kappa-极值三次方程)
4. [第二阶段：曲率参数化插值函数 $\tilde{\mathbf{F}}_i(u, a_i)$ 与可行凸域 $\Omega_i$](#4-第二阶段曲率参数化插值函数-tildemathbf_f_iu-a_i-与可行凸域-omega_i)
5. [第三阶段：四次 Bézier 混合函数 $B_{v,w}(t)$ 及其端点导数推导](#5-第三阶段四次-bézier-混合函数-b_vwt-及其端点导数推导)
6. [第四阶段：混合样条 $\mathbf{C}_i(t)$、$G^2$ 连续线性约束与 LMC 二次不等式](#6-第四阶段混合样条-mathbf_citg2-连续线性约束与-lmc-二次不等式)
7. [边界与退化情形处理（开曲线与平点/共线点）](#7-边界与退化情形处理开曲线与平点共线点)
8. [面向编码实现的完整算法步骤（第 3 项交接规范）](#8-面向编码实现的完整算法步骤第-3-项交接规范)
9. [面向对比实验的曲率评估指标与 B 样条对照公式（第 4 项交接规范）](#9-面向对比实验的曲率评估指标与-b-样条对照公式第-4-项交接规范)

---

## 1. 问题定义与全局符号表

给定平面上一段有序离散控制点序列 $\{\mathbf{p}_i\}_{i=1}^k \subset \mathbb{R}^2$（开曲线或闭合曲线），以及每个控制点对应的局部曲率调节参数 $\{a_i\}_{i=1}^k \subset \mathbb{R}^+$（默认 $a_i = 1$）。目标是构造分段光滑平面曲线 $\{\mathbf{C}_i(t)\}_{i}$，使其满足：

1. **精确插值**：曲线严格经过所有控制点（$\mathbf{C}_i(0) = \mathbf{p}_i,\; \mathbf{C}_i(1) = \mathbf{p}_{i+1}$）；
2. **$G^2$ 连续性**：相邻曲线段在连接点 $\mathbf{p}_i$ 处具有相同的单位切向量与带符号曲率（$\kappa_{\mathbf{C}, i-1}(1) = \kappa_{\mathbf{C}, i}(0)$）；
3. **局部最大曲率（LMC, Local Maximum Curvature）**：绝对曲率 $|\kappa(t)|$ 的局部极大值严格落在控制点 $\mathbf{p}_i$ 处；
4. **紧支集与局部求解**：修改单个 $\mathbf{p}_i$ 或 $a_i$ 仅影响局部相邻段，无需全局优化；
5. **无尖点与无自交**：单段无尖点/自交，且相邻曲线段互不相交。

| 符号 | 含义 | 取值范围 / 维度 |
| :--- | :--- | :--- |
| $\mathbf{p}_i$ | 第 $i$ 个给定插值控制点（闭曲线下标按 $\bmod k$ 循环；开曲线补虚拟点 $\mathbf{p}_0, \mathbf{p}_{k+1}$） | $\mathbb{R}^2$ |
| $a_i$ | 控制点 $\mathbf{p}_i$ 处的曲率调节参数（越大越尖锐，越小越平缓） | $\mathbb{R}^+$（常用 $[0.3, 4.0]$） |
| $\mathbf{r}_i(t)$ | 经过 $\mathbf{p}_{i-1}, \mathbf{p}_i, \mathbf{p}_{i+1}$ 的局部二次 Bézier 参考曲线 | $[0,1] \to \mathbb{R}^2$ |
| $t_i, \mathbf{q}_i$ | 使 $\mathbf{r}_i(t_i)=\mathbf{p}_i$ 且 $\mathbf{r}_i$ 在 $t_i$ 达曲率极大值的参数与中间 Bézier 控制点 | $t_i \in (0,1),\; \mathbf{q}_i \in \mathbb{R}^2$ |
| $\tilde{\mathbf{F}}_i(u, a_i)$ | 以 $\mathbf{p}_i$ 为原点、含曲率调节参数 $a_i$ 的局部二次抛物线插值函数 | $u \in [u_{i,0}, u_{i,2}]$ |
| $\mathbf{f}_{i,0}, \mathbf{f}_{i,1}, \mathbf{f}_{i,2}$ | 重参数化二次 Bézier 段 $\mathbf{F}_i(\tau)$ 的三个控制点 | $\mathbb{R}^2$ |
| $s_i$ | $\mathbf{F}_i(s_i) = \mathbf{p}_i$ 对应的局部参数比例 | $s_i = \frac{-u_{i,0}}{u_{i,2}-u_{i,0}} \in (0,1)$ |
| $\Omega_i$ | 由 $\mathbf{p}_i$ 与 $\mathbf{p}_{i+1}$ 处直角锥相交形成的凸四边形可行域 | $\subset \mathbb{R}^2$ |
| $B_i(t) = B_{v_i, w_i}(t)$ | 第 $i$ 段上的四次 Bézier 混合函数（参数为 $v_i, w_i$） | $[0,1] \to [0,1]$ |
| $\mathbf{C}_i(t)$ | 连接 $\mathbf{p}_i$ 与 $\mathbf{p}_{i+1}$ 的第 $i$ 段最终插值样条 | $t \in [0,1] \to \mathbb{R}^2$ |

---

## 2. 平面曲线曲率与局部极大曲率（LMC）判据

对于平面正则参数曲线 $\gamma(t) = (x(t), y(t))^\top \in \mathbb{R}^2$（$\|\gamma'(t)\| > 0$），记二维叉积行列式为：

$$\det(\mathbf{u}, \mathbf{v}) = u_x v_y - u_y v_x$$

则带符号曲率（Signed Curvature）及其对参数 $t$ 的一阶导数为：

$$\kappa(t) = \frac{\det(\gamma'(t), \gamma''(t))}{\|\gamma'(t)\|^3}$$

$$\kappa'(t) = \frac{\det(\gamma'(t), \gamma'''(t))\,\|\gamma'(t)\|^2 - 3\,\langle \gamma'(t), \gamma''(t)\rangle\,\det(\gamma'(t), \gamma''(t))}{\|\gamma'(t)\|^5}$$

**局部极大曲率（LMC）判据**：论文中“曲率局部极大值”指绝对曲率 $|\kappa(t)|$（等价于 $\kappa^2(t)$）的局部极大值。因为 $\frac{d}{dt}\big(\kappa^2(t)\big) = 2\kappa(t)\kappa'(t)$，在区间端点处：
- 在段起点 $t = 0^+$（即 $\mathbf{p}_i$ 右侧），$|\kappa_{\mathbf{C}, i}(t)|$ 沿 $t$ 增大方向递减的充分条件为：
  $$\kappa_{\mathbf{C}, i}(0)\,\kappa'_{\mathbf{C}, i}(0) < 0$$
  （若逆时针绕向 $\kappa_{\mathbf{C}, i}(0) > 0$，即等价于 $\kappa'_{\mathbf{C}, i}(0) < 0$）。
- 在段终点 $t = 1^-$（即 $\mathbf{p}_{i+1}$ 左侧），$|\kappa_{\mathbf{C}, i}(t)|$ 沿 $t$ 增大方向递增并在 $t=1$ 达到峰值的充分条件为：
  $$\kappa_{\mathbf{C}, i}(1)\,\kappa'_{\mathbf{C}, i}(1) > 0$$
  （若 $\kappa_{\mathbf{C}, i}(1) > 0$，即等价于 $\kappa'_{\mathbf{C}, i}(1) > 0$）。

---

## 3. 第一阶段：局部二次 Bézier 参考曲线 $\mathbf{r}_i(t)$ 与 $\kappa$ 极值三次方程

对于任意内部控制点 $\mathbf{p}_i$ 及其紧邻前后控制点 $\mathbf{p}_{i-1}, \mathbf{p}_{i+1}$（假设暂不共线），构造一条二次 Bézier 曲线：

$$\mathbf{r}_i(t) = (1-t)^2 \mathbf{p}_{i-1} + 2t(1-t)\mathbf{q}_i + t^2 \mathbf{p}_{i+1}, \quad t \in [0, 1]$$

要求 $\mathbf{r}_i(t_i) = \mathbf{p}_i$（$t_i \in (0, 1)$），从而唯一反解出中间控制点 $\mathbf{q}_i$：

$$\mathbf{q}_i = \frac{\mathbf{p}_i - (1-t_i)^2 \mathbf{p}_{i-1} - t_i^2 \mathbf{p}_{i+1}}{2t_i(1-t_i)}$$

因为 $\mathbf{r}_i(t)$ 是二次多项式，其二阶导数为常向量（$\mathbf{r}'''_i(t) \equiv \mathbf{0}$）：

$$\mathbf{r}'_i(t) = 2(1-t)(\mathbf{q}_i - \mathbf{p}_{i-1}) + 2t(\mathbf{p}_{i+1} - \mathbf{q}_i), \qquad \mathbf{r}''_i(t) = 2(\mathbf{p}_{i-1} - 2\mathbf{q}_i + \mathbf{p}_{i+1})$$

将 $\mathbf{r}'''_i \equiv \mathbf{0}$ 代入第 2 节的 $\kappa'(t)$ 公式，得：

$$\kappa'_{\mathbf{r}_i}(t_i) = 0 \iff \langle \mathbf{r}'_i(t_i),\; \mathbf{r}''_i(t_i)\rangle = 0$$

即**曲率极大值点处切向量与常加速向量严格正交**。利用 $\mathbf{p}_{i-1} = \mathbf{r}_i(0)$、$\mathbf{p}_{i+1} = \mathbf{r}_i(1)$ 的 Taylor 展开：

$$\mathbf{p}_{i-1} - \mathbf{p}_i = -t_i \mathbf{r}'_i(t_i) + \frac{1}{2}t_i^2 \mathbf{r}''_i(t_i), \qquad \mathbf{p}_{i+1} - \mathbf{p}_i = (1-t_i)\mathbf{r}'_i(t_i) + \frac{1}{2}(1-t_i)^2 \mathbf{r}''_i(t_i)$$

消去 $\mathbf{r}''_i(t_i)$ 并利用 $\langle \mathbf{r}'_i(t_i), \mathbf{r}''_i(t_i)\rangle = 0$，可推导得到与 $\kappa$-Curves 同型的关于 $t_i$ 的**一元三次方程**：

$$\|\mathbf{p}_{i+1} - \mathbf{p}_{i-1}\|^2\, t_i^3 + 3\langle \mathbf{p}_{i+1} - \mathbf{p}_{i-1},\; \mathbf{p}_{i-1} - \mathbf{p}_i\rangle\, t_i^2 + \langle 3\mathbf{p}_{i-1} - 2\mathbf{p}_i - \mathbf{p}_{i+1},\; \mathbf{p}_{i-1} - \mathbf{p}_i\rangle\, t_i - \|\mathbf{p}_{i-1} - \mathbf{p}_i\|^2 = 0$$

**根的存在性与唯一性验证**：记左边三次多项式为 $P_i(t)$：
- $P_i(0) = -\|\mathbf{p}_{i-1} - \mathbf{p}_i\|^2 < 0$；
- $P_i(1) = \|\mathbf{p}_{i+1} - \mathbf{p}_i\|^2 > 0$；
- 因此 $P_i(t)=0$ 在 $(0,1)$ 内必有唯一实根 $t_i$（可用求根公式或牛顿/二分法在毫秒级求得）。

由 $\mathbf{r}'_i(t_i) \perp \mathbf{r}''_i(t_i)$，还顺带获得两点极其重要的几何性质：
1. $\mathbf{p}_{i-1}$ 和 $\mathbf{p}_{i+1}$ 位于切线 $\mathbf{r}'_i(t_i)$ 的**同侧**（即 $\mathbf{r}''_i(t_i)$ 指向的一侧）：
   $$\det\big(\mathbf{r}'_i(t_i),\, \mathbf{p}_{i-1}-\mathbf{p}_i\big) = \frac{1}{2}t_i^2 \det\big(\mathbf{r}'_i(t_i),\, \mathbf{r}''_i(t_i)\big), \qquad \det\big(\mathbf{r}'_i(t_i),\, \mathbf{p}_{i+1}-\mathbf{p}_i\big) = \frac{1}{2}(1-t_i)^2 \det\big(\mathbf{r}'_i(t_i),\, \mathbf{r}''_i(t_i)\big)$$
2. 在正交局部标架 $\{\mathbf{r}'_i(t_i), \mathbf{r}''_i(t_i)\}$ 下，$\mathbf{p}_{i+1}-\mathbf{p}_i$ 的坐标为 $\big(1-t_i,\, \frac{1}{2}(1-t_i)^2\big)$，两分量均严格大于 $0$；$\mathbf{p}_{i-1}-\mathbf{p}_i$ 在 $\{-\mathbf{r}'_i(t_i), \mathbf{r}''_i(t_i)\}$ 下的坐标为 $\big(t_i,\, \frac{1}{2}t_i^2\big)$，同样均严格大于 $0$。

---

## 4. 第二阶段：曲率参数化插值函数 $\tilde{\mathbf{F}}_i(u, a_i)$ 与可行凸域 $\Omega_i$

### 4.1 曲率参数化抛物线 $\tilde{\mathbf{F}}_i(u, a_i)$

为了允许用户在每个控制点 $\mathbf{p}_i$ 处独立调节局部尖锐程度而不改变切线方向和正交性，论文引入曲率调节参数 $a_i > 0$，构造局部插值曲线：

$$\tilde{\mathbf{F}}_i(u, a_i) = \mathbf{p}_i + u\,\mathbf{r}'_i(t_i) + \frac{a_i}{2}\,u^2\,\mathbf{r}''_i(t_i), \qquad u \in [u_{i,0},\; u_{i,2}]$$

其中 $u_{i,0} < 0 < u_{i,2}$。直接求导可得在 $u = 0$（即 $\mathbf{p}_i$）处：
- $\tilde{\mathbf{F}}_i(0, a_i) = \mathbf{p}_i$
- $\tilde{\mathbf{F}}'_i(0, a_i) = \mathbf{r}'_i(t_i)$
- $\tilde{\mathbf{F}}''_i(0, a_i) = a_i\,\mathbf{r}''_i(t_i)$
- $\tilde{\mathbf{F}}'''_i(u, a_i) \equiv \mathbf{0}$

因此：
1. **切线不变、曲率线性缩放**：
   $$\kappa_{\tilde{\mathbf{F}}_i}(0) = \frac{\det\big(\mathbf{r}'_i(t_i),\, a_i\mathbf{r}''_i(t_i)\big)}{\|\mathbf{r}'_i(t_i)\|^3} = a_i\,\kappa_{\mathbf{r}_i}(t_i)$$
   增大 $a_i$ 直接成比例放大 $\mathbf{p}_i$ 处的峰值曲率（曲线更尖锐），减小 $a_i$ 则使峰值更平缓。
2. **自动保持局部最大曲率**：因为 $\langle \tilde{\mathbf{F}}'_i(0), \tilde{\mathbf{F}}''_i(0)\rangle = a_i\langle \mathbf{r}'_i(t_i), \mathbf{r}''_i(t_i)\rangle = 0$，所以 $\kappa'_{\tilde{\mathbf{F}}_i}(0) = 0$ 对任意 $a_i > 0$ 恒成立。

### 4.2 凸四边形可行域 $\Omega_i$ 与 $F$-点截断参数 $(u_{i,0}, u_{i,2})$

在相邻控制点 $\mathbf{p}_i$ 与 $\mathbf{p}_{i+1}$ 之间，分别以两条正交射线为边界定义两个**凸直角区域（直角锥）**：

- 在 $\mathbf{p}_i$ 处（向前半锥 $\mathcal{K}_i^+$）：
  $$l_1 = \{\mathbf{p}_i + \theta\,\mathbf{r}'_i(t_i) \mid \theta \ge 0\}, \qquad l_2 = \{\mathbf{p}_i + \theta\,\mathbf{r}''_i(t_i) \mid \theta \ge 0\}$$
  $$\mathcal{K}_i^+ = \big\{\mathbf{x} \in \mathbb{R}^2 \;\big|\; \langle \mathbf{x} - \mathbf{p}_i,\, \mathbf{r}'_i(t_i)\rangle \ge 0 \;\land\; \langle \mathbf{x} - \mathbf{p}_i,\, \mathbf{r}''_i(t_i)\rangle \ge 0\big\}$$
- 在 $\mathbf{p}_{i+1}$ 处（向后半锥 $\mathcal{K}_{i+1}^-$）：
  $$l_3 = \{\mathbf{p}_{i+1} - \theta\,\mathbf{r}'_{i+1}(t_{i+1}) \mid \theta \ge 0\}, \qquad l_4 = \{\mathbf{p}_{i+1} + \theta\,\mathbf{r}''_{i+1}(t_{i+1}) \mid \theta \ge 0\}$$
  $$\mathcal{K}_{i+1}^- = \big\{\mathbf{x} \in \mathbb{R}^2 \;\big|\; \langle \mathbf{x} - \mathbf{p}_{i+1},\, -\mathbf{r}'_{i+1}(t_{i+1})\rangle \ge 0 \;\land\; \langle \mathbf{x} - \mathbf{p}_{i+1},\, \mathbf{r}''_{i+1}(t_{i+1})\rangle \ge 0\big\}$$

令可行域为其交集：

$$\Omega_i = \mathcal{K}_i^+ \cap \mathcal{K}_{i+1}^-$$

**关键几何性质（Theorem 4.2 支撑核心）**：
1. 因为 $\mathbf{p}_{i+1} \in \mathcal{K}_i^+$ 且 $\mathbf{p}_i \in \mathcal{K}_{i+1}^-$，线段 $\mathbf{p}_i\mathbf{p}_{i+1}$ 严格含于 $\Omega_i$，故 $\Omega_i$ 恒为非空凸区域（典型情况下为由 $l_1, l_2, l_3, l_4$ 围成的凸四边形）。
2. 对任意 $u \ge 0$，$\tilde{\mathbf{F}}_i(u, a_i) \in \mathcal{K}_i^+$ 自动成立；因此只需使 $u_{i,2} > 0$ 落在 $\mathcal{K}_{i+1}^-$ 内，即解两条二次不等式（与 $l_3, l_4$ 求交）：
   $$\langle \tilde{\mathbf{F}}_i(u_{i,2}, a_i) - \mathbf{p}_{i+1},\; -\mathbf{r}'_{i+1}(t_{i+1})\rangle \ge 0, \qquad \langle \tilde{\mathbf{F}}_i(u_{i,2}, a_i) - \mathbf{p}_{i+1},\; \mathbf{r}''_{i+1}(t_{i+1})\rangle \ge 0$$
3. 对称地，对任意 $u \le 0$，$\tilde{\mathbf{F}}_{i+1}(u, a_{i+1}) \in \mathcal{K}_{i+1}^-$ 自动成立；只需使 $u_{i+1,0} < 0$ 落在 $\mathcal{K}_i^+$ 内，即解两条二次不等式（与 $l_1, l_2$ 求交）：
   $$\langle \tilde{\mathbf{F}}_{i+1}(u_{i+1,0}, a_{i+1}) - \mathbf{p}_i,\; \mathbf{r}'_i(t_i)\rangle \ge 0, \qquad \langle \tilde{\mathbf{F}}_{i+1}(u_{i+1,0}, a_{i+1}) - \mathbf{p}_i,\; \mathbf{r}''_i(t_i)\rangle \ge 0$$

记满足上述条件的最大可行上界为 $u_{i,2}^{\max} > 0$、最小可行下界为 $u_{i+1,0}^{\min} < 0$，可取安全缩放系数 $\eta \in (0, 1)$（如 $\eta = 0.5 \sim 0.85$）：

$$u_{i,2} = \eta\,u_{i,2}^{\max}, \qquad u_{i+1,0} = \eta\,u_{i+1,0}^{\min}$$

于是整段子弧 $\tilde{\mathbf{F}}_i([0, u_{i,2}], a_i)$ 与 $\tilde{\mathbf{F}}_{i+1}([u_{i+1,0}, 0], a_{i+1})$ **完全落在凸集 $\Omega_i$ 内部**。由于最终曲线 $\mathbf{C}_i(t)$ 是这两段子弧的凸组合（$0 \le B_i(t) \le 1$），$\mathbf{C}_i(t)$ 也必然完全落于 $\Omega_i$ 内；又因 $\Omega_i$ 与 $\Omega_{i+1}$ 在 $\mathbf{p}_{i+1}$ 处分居由 $l_2, l_4$ 等界定的不同半平面，从而保证了**相邻段不相交**与**无自交**。

### 4.3 规范化为标准二次 Bézier 段 $\mathbf{F}_i(\tau)$

定义端点（即论文中的 $F$-points）：

$$\mathbf{f}_{i,0} = \tilde{\mathbf{F}}_i(u_{i,0}, a_i), \qquad \mathbf{f}_{i,2} = \tilde{\mathbf{F}}_i(u_{i,2}, a_i)$$

通过线性重参数化 $u(\tau) = u_{i,0} + (u_{i,2} - u_{i,0})\tau,\; \tau \in [0, 1]$，得到标准二次 Bézier 曲线：

$$\mathbf{F}_i(\tau) = \tilde{\mathbf{F}}_i\big(u_{i,0} + (u_{i,2} - u_{i,0})\tau,\; a_i\big) = (1-\tau)^2\mathbf{f}_{i,0} + 2\tau(1-\tau)\mathbf{f}_{i,1} + \tau^2\mathbf{f}_{i,2}$$

其中 $\mathbf{F}_i(0)=\mathbf{f}_{i,0},\; \mathbf{F}_i(1)=\mathbf{f}_{i,2}$，插值 $\mathbf{p}_i$ 对应的参数 $s_i$ 与中间控制点 $\mathbf{f}_{i,1}$ 为：

$$s_i = \frac{-u_{i,0}}{u_{i,2} - u_{i,0}} \in (0, 1), \qquad \mathbf{f}_{i,1} = \frac{\mathbf{p}_i - (1-s_i)^2 \mathbf{f}_{i,0} - s_i^2 \mathbf{f}_{i,2}}{2(1-s_i)s_i}$$

> **注**：若不经 $\tilde{\mathbf{F}}_i$ 构造而是直接给定一般 $F$-点 $\{\mathbf{f}_{i,0}, \mathbf{f}_{i,2}\}$，则 $s_i$ 需先解同型三次方程  
> $\|\mathbf{f}_{i,2} - \mathbf{f}_{i,0}\|^2 s_i^3 + 3\langle \mathbf{f}_{i,2} - \mathbf{f}_{i,0},\, \mathbf{f}_{i,0} - \mathbf{p}_i\rangle s_i^2 + \langle 3\mathbf{f}_{i,0} - 2\mathbf{p}_i - \mathbf{f}_{i,2},\, \mathbf{f}_{i,0} - \mathbf{p}_i\rangle s_i - \|\mathbf{f}_{i,0} - \mathbf{p}_i\|^2 = 0$。  
> 而在由 $\tilde{\mathbf{F}}_i(u, a_i)$ 构造的方案中，因 $\langle \mathbf{r}'_i(t_i), \mathbf{r}''_i(t_i)\rangle = 0$，$s_i = \frac{-u_{i,0}}{u_{i,2}-u_{i,0}}$ 自动满足该三次方程。

并且 $\mathbf{F}_i$ 在 $\tau = s_i$ 处的导数为：

$$\mathbf{F}'_i(s_i) = (u_{i,2} - u_{i,0})\,\mathbf{r}'_i(t_i), \qquad \mathbf{F}''_i(s_i) = a_i(u_{i,2} - u_{i,0})^2\,\mathbf{r}''_i(t_i)$$

---

## 5. 第三阶段：四次 Bézier 混合函数 $B_{v,w}(t)$ 及其端点导数推导

为在满足 $G^2$ 连续的同时提供两个独立自由度 $(v, w)$ 来调节两端局部曲率导数，论文采用一条平面**四次 Bézier 曲线**定义标量混合函数 $B_{v,w}(t)$。取五个二维控制点（$v, w \in (0, 0.5]$）：

$$\mathbf{b}_0 = (0,\, 1), \quad \mathbf{b}_1 = (v,\, 1), \quad \mathbf{b}_2 = (0.5,\, 0.5), \quad \mathbf{b}_3 = (1-w,\, 0), \quad \mathbf{b}_4 = (1,\, 0)$$

参数方程为（$u \in [0, 1]$）：

$$\big(x(u),\, y(u)\big) = \sum_{m=0}^{4} \binom{4}{m}(1-u)^{4-m} u^m\, \mathbf{b}_m$$

展开多项式显式表达式：

$$x(u) = 4v\,u(1-u)^3 + 3u^2(1-u)^2 + 4(1-w)\,u^3(1-u) + u^4$$

$$y(u) = (1-u)^4 + 4u(1-u)^3 + 3u^2(1-u)^2 = 1 - 3u^2 + 2u^3$$

**单调性与可逆性**：
对 $u \in (0, 1)$ 求导：
- $x'(u) = 4\big[v(1-u)^3 + 3(0.5-v)u(1-u)^2 + 3(0.5-w)u^2(1-u) + wu^3\big]$。当 $v, w \in (0, 0.5]$ 时，各项系数全非负且不可能同时为零，故 $x'(u) > 0$，映射 $t = x(u): [0,1]\to[0,1]$ **严格单调递增、全局可逆**；
- $y'(u) = -6u(1-u) \le 0$，故混合函数：
  $$B_{v,w}(t) = y\big(x^{-1}(t)\big) \in [0, 1]$$
  在 $[0, 1]$ 上光滑且**严格单调递减**（保证混合结果为纯凸组合）。

### 端点 $t = 0$ 与 $t = 1$ 处的 $0 \sim 3$ 阶导数推导

在 $u = 0$（即 $t = 0$）处，展开 $x(u)$ 的幂级数：

$$x(u) = c_1 u + c_2 u^2 + c_3 u^3 + c_4 u^4$$

其中 $c_1 = 4v,\; c_2 = 3 - 12v$。对 $t = x(u)$ 做幂级数反演：

$$u(t) = \frac{1}{c_1} t - \frac{c_2}{c_1^3} t^2 + O(t^3)$$

代入 $y(u) = 1 - 3u^2 + 2u^3$：

$$B_{v,w}(t) = 1 - 3\left(\frac{t}{c_1} - \frac{c_2}{c_1^3}t^2\right)^2 + 2\left(\frac{t}{c_1}\right)^3 + O(t^4) = 1 - \frac{3}{c_1^2}t^2 + \frac{6c_2 + 2c_1}{c_1^4}t^3 + O(t^4)$$

将 $c_1 = 4v,\; c_2 = 3 - 12v$ 代入，直接读出 $t=0$ 处各阶导数：

$$B_{v,w}(0) = 1, \qquad B'_{v,w}(0) = 0$$

$$B''_{v,w}(0) = -\frac{6}{16v^2} = -\frac{3}{8v^2}$$

$$B'''_{v,w}(0) = 6 \cdot \frac{6(3-12v) + 2(4v)}{(4v)^4} = 6 \cdot \frac{18 - 64v}{256v^4} = \frac{27 - 96v}{64v^4}$$

由控制点中心对称关系 $B_{v,w}(t) = 1 - B_{w,v}(1-t)$，立刻得到 $t = 1$（即 $u = 1$）处的对称导数公式：

$$B_{v,w}(1) = 0, \qquad B'_{v,w}(1) = 0$$

$$B''_{v,w}(1) = \frac{3}{8w^2}$$

$$B'''_{v,w}(1) = \frac{27 - 96w}{64w^4}$$

---

## 6. 第四阶段：混合样条 $\mathbf{C}_i(t)$、$G^2$ 连续线性约束与 LMC 二次不等式

### 6.1 曲线段混合表达式与端点导数

第 $i$ 段曲线 $\mathbf{C}_i(t) : [0, 1] \to \mathbb{R}^2$ 连接 $\mathbf{p}_i$ 与 $\mathbf{p}_{i+1}$，定义为相邻两段 $\mathbf{F}_i$ 与 $\mathbf{F}_{i+1}$ 的混合：

$$\mathbf{C}_i(t) = \mathbf{F}_i\big(s_i + (1-s_i)t\big)\, B_i(t) + \mathbf{F}_{i+1}\big(s_{i+1}t\big)\,\big(1 - B_i(t)\big)$$

其中 $B_i(t) = B_{v_i, w_i}(t)$。为书写紧凑，记两个被混合子段：

$$\mathbf{G}_i^+(t) = \mathbf{F}_i\big(s_i + (1-s_i)t\big), \qquad \mathbf{G}_{i+1}^-(t) = \mathbf{F}_{i+1}(s_{i+1}t)$$

利用 $B_i(0)=1,\; B'_i(0)=0$ 以及 $\mathbf{F}'''_i \equiv \mathbf{0}$，在 $t = 0$（即点 $\mathbf{p}_i$ 右侧）处求 $0 \sim 3$ 阶导数：

$$\mathbf{C}_i(0) = \mathbf{G}_i^+(0) = \mathbf{p}_i$$

$$\mathbf{C}'_i(0) = (\mathbf{G}_i^+)'(0) = (1-s_i)\mathbf{F}'_i(s_i)$$

$$\mathbf{C}''_i(0) = (1-s_i)^2\mathbf{F}''_i(s_i) + B''_i(0)\big(\mathbf{p}_i - \mathbf{f}_{i+1,0}\big) = (1-s_i)^2\mathbf{F}''_i(s_i) - \frac{3}{8v_i^2}\big(\mathbf{p}_i - \mathbf{f}_{i+1,0}\big)$$

$$\mathbf{C}'''_i(0) = -\frac{9}{8v_i^2}\Big((1-s_i)\mathbf{F}'_i(s_i) - s_{i+1}\mathbf{F}'_{i+1}(0)\Big) + \frac{27 - 96v_i}{64v_i^4}\big(\mathbf{p}_i - \mathbf{f}_{i+1,0}\big)$$

同理，对第 $i-1$ 段在 $t = 1$（即同一点 $\mathbf{p}_i$ 左侧，此时 $B_{i-1}(1)=0,\; B'_{i-1}(1)=0$）：

$$\mathbf{C}_{i-1}(1) = \mathbf{G}_i^-(1) = \mathbf{p}_i$$

$$\mathbf{C}'_{i-1}(1) = (\mathbf{G}_i^-)'(1) = s_i\mathbf{F}'_i(s_i)$$

$$\mathbf{C}''_{i-1}(1) = s_i^2\mathbf{F}''_i(s_i) + B''_{i-1}(1)\big(\mathbf{f}_{i-1,2} - \mathbf{p}_i\big) = s_i^2\mathbf{F}''_i(s_i) + \frac{3}{8w_{i-1}^2}\big(\mathbf{f}_{i-1,2} - \mathbf{p}_i\big)$$

$$\mathbf{C}'''_{i-1}(1) = \frac{9}{8w_{i-1}^2}\Big((1-s_{i-1})\mathbf{F}'_{i-1}(1) - s_i\mathbf{F}'_i(s_i)\Big) + \frac{27 - 96w_{i-1}}{64w_{i-1}^4}\big(\mathbf{f}_{i-1,2} - \mathbf{p}_i\big)$$

### 6.2 $G^0, G^1$ 自动满足与 $G^2$ 连续性的线性化简

1. **$G^0$ 连续**：$\mathbf{C}_{i-1}(1) = \mathbf{p}_i = \mathbf{C}_i(0)$ 恒成立。
2. **$G^1$ 连续**：$\mathbf{C}'_{i-1}(1) = s_i\mathbf{F}'_i(s_i)$ 与 $\mathbf{C}'_i(0) = (1-s_i)\mathbf{F}'_i(s_i)$ 同向共线（因 $s_i \in (0,1)$），自动满足 $G^1$ 切向连续。
3. **$G^2$ 连续**：分别计算点 $\mathbf{p}_i$ 左侧与右侧的带符号曲率：

$$\kappa_{\mathbf{C}, i-1}(1) = \frac{\det(\mathbf{C}'_{i-1}(1), \mathbf{C}''_{i-1}(1))}{\|\mathbf{C}'_{i-1}(1)\|^3} = \kappa_{\mathbf{F}_i}(s_i) + \frac{3}{8w_{i-1}^2\, s_i^2} \frac{\det\big(\mathbf{F}'_i(s_i),\; \mathbf{f}_{i-1,2} - \mathbf{p}_i\big)}{\|\mathbf{F}'_i(s_i)\|^3}$$

$$\kappa_{\mathbf{C}, i}(0) = \frac{\det(\mathbf{C}'_i(0), \mathbf{C}''_i(0))}{\|\mathbf{C}'_i(0)\|^3} = \kappa_{\mathbf{F}_i}(s_i) + \frac{3}{8v_i^2\,(1-s_i)^2} \frac{\det\big(\mathbf{F}'_i(s_i),\; \mathbf{f}_{i+1,0} - \mathbf{p}_i\big)}{\|\mathbf{F}'_i(s_i)\|^3}$$

> **关键观察**：两侧的基准曲率 $\kappa_{\mathbf{F}_i}(s_i)$ **完全抵消**！且曲率偏移量满足 $|\kappa_{\mathbf{C},i}(0) - \kappa_{\mathbf{F}_i}(s_i)| \propto v_i^{-2}$、$|\kappa_{\mathbf{C},i-1}(1) - \kappa_{\mathbf{F}_i}(s_i)| \propto w_{i-1}^{-2}$。

令 $\kappa_{\mathbf{C}, i-1}(1) = \kappa_{\mathbf{C}, i}(0)$，整理得：

$$\frac{\det\big(\mathbf{F}'_i(s_i),\; \mathbf{f}_{i-1,2} - \mathbf{p}_i\big)}{s_i^2\, w_{i-1}^2} = \frac{\det\big(\mathbf{F}'_i(s_i),\; \mathbf{f}_{i+1,0} - \mathbf{p}_i\big)}{(1-s_i)^2\, v_i^2}$$

因为 $\mathbf{f}_{i-1,2} \in \Omega_{i-1} \subset \mathcal{K}_i^-$ 且 $\mathbf{f}_{i+1,0} \in \Omega_i \subset \mathcal{K}_i^+$，两个点相对 $\mathbf{p}_i$ 均严格落在 $\mathbf{r}''_i(t_i)$ 指向的同侧半平面内，所以上述两个行列式**恒同号**（非零且同号）。两边开正平方根，**$G^2$ 连续性约束立即化简为 $v_i$ 与 $w_{i-1}$ 之间的线性比例方程**：

$$v_i = \rho_i\, w_{i-1}, \qquad \rho_i = \frac{s_i}{1-s_i}\sqrt{\frac{\det\big(\mathbf{F}'_i(s_i),\; \mathbf{f}_{i+1,0} - \mathbf{p}_i\big)}{\det\big(\mathbf{F}'_i(s_i),\; \mathbf{f}_{i-1,2} - \mathbf{p}_i\big)}} > 0$$

> **重要结构优势**：每个顶点 $\mathbf{p}_i$ 处的 $G^2$ 约束只耦合 $(w_{i-1}, v_i)$ 这一对局部参数，不同顶点之间的 $(w_{i-1}, v_i)$ **完全解耦**！

### 6.3 局部最大曲率（LMC）的解耦二次不等式

在 $\mathbf{p}_i$ 右侧（段 $i$ 的 $t=0$），令：
- $\mathbf{c}_1 = \mathbf{C}'_i(0) = (1-s_i)\mathbf{F}'_i(s_i)$
- $\mathbf{A}_2 = (1-s_i)^2\mathbf{F}''_i(s_i)$（满足 $\langle \mathbf{c}_1, \mathbf{A}_2\rangle = 0$！）
- $\mathbf{d}_R = \mathbf{p}_i - \mathbf{f}_{i+1,0}$
- $\mathbf{D}_R = (1-s_i)\mathbf{F}'_i(s_i) - s_{i+1}\mathbf{F}'_{i+1}(0)$

则 $\mathbf{C}''_i(0) = \mathbf{A}_2 - \frac{3}{8v_i^2}\mathbf{d}_R$，$\mathbf{C}'''_i(0) = -\frac{9}{8v_i^2}\mathbf{D}_R + \frac{27-96v_i}{64v_i^4}\mathbf{d}_R$。  
由于 $\langle \mathbf{c}_1, \mathbf{A}_2\rangle = 0$，内积 $\langle \mathbf{c}_1, \mathbf{C}''_i(0)\rangle = -\frac{3}{8v_i^2}\langle \mathbf{c}_1, \mathbf{d}_R\rangle$ 中**没有 $v_i^0$ 常数项**！将其代入曲率导数分子并同乘以 $64v_i^4 > 0$，所有 $v_i^4, v_i^3$ 高次项自动消失，直接化简为关于 $v_i$ 的**二次函数**：

$$\Phi_i^+(v_i) = 64v_i^4\Big(\det(\mathbf{c}_1, \mathbf{C}'''_i(0))\|\mathbf{c}_1\|^2 - 3\langle \mathbf{c}_1, \mathbf{C}''_i(0)\rangle\det(\mathbf{c}_1, \mathbf{C}''_i(0))\Big) = \alpha_R\, v_i^2 + \beta_R\, v_i + \gamma_R$$

其中系数全为已知局部几何量：

$$\alpha_R = -72\det(\mathbf{c}_1, \mathbf{D}_R)\|\mathbf{c}_1\|^2 + 72\langle \mathbf{c}_1, \mathbf{d}_R\rangle\det(\mathbf{c}_1, \mathbf{A}_2)$$

$$\beta_R = -96\det(\mathbf{c}_1, \mathbf{d}_R)\|\mathbf{c}_1\|^2$$

$$\gamma_R = 27\det(\mathbf{c}_1, \mathbf{d}_R)\|\mathbf{c}_1\|^2 - 27\langle \mathbf{c}_1, \mathbf{d}_R\rangle\det(\mathbf{c}_1, \mathbf{d}_R)$$

同时 $\mathbf{C}_i(0)$ 的曲率符号与 $64v_i^2 \det(\mathbf{c}_1, \mathbf{C}''_i(0)) = 64\det(\mathbf{c}_1, \mathbf{A}_2)v_i^2 - 24\det(\mathbf{c}_1, \mathbf{d}_R)$ 相同。LMC 要求 $\kappa_{\mathbf{C},i}(0)\,\kappa'_{\mathbf{C},i}(0) < 0$，即：

$$\Big(64\det(\mathbf{c}_1, \mathbf{A}_2)v_i^2 - 24\det(\mathbf{c}_1, \mathbf{d}_R)\Big)\cdot \big(\alpha_R v_i^2 + \beta_R v_i + \gamma_R\big) < 0$$

同理，在 $\mathbf{p}_i$ 左侧（段 $i-1$ 的 $t=1$），令：
- $\tilde{\mathbf{c}}_1 = \mathbf{C}'_{i-1}(1) = s_i\mathbf{F}'_i(s_i)$
- $\tilde{\mathbf{A}}_2 = s_i^2\mathbf{F}''_i(s_i)$（同样满足 $\langle \tilde{\mathbf{c}}_1, \tilde{\mathbf{A}}_2\rangle = 0$）
- $\mathbf{d}_L = \mathbf{f}_{i-1,2} - \mathbf{p}_i$
- $\mathbf{D}_L = (1-s_{i-1})\mathbf{F}'_{i-1}(1) - s_i\mathbf{F}'_i(s_i)$

则 LMC 条件 $\kappa_{\mathbf{C},i-1}(1)\,\kappa'_{\mathbf{C},i-1}(1) > 0$ 化简为关于 $w_{i-1}$ 的**解耦二次不等式**：

$$\Big(64\det(\tilde{\mathbf{c}}_1, \tilde{\mathbf{A}}_2)w_{i-1}^2 + 24\det(\tilde{\mathbf{c}}_1, \mathbf{d}_L)\Big)\cdot \big(\alpha_L w_{i-1}^2 + \beta_L w_{i-1} + \gamma_L\big) > 0$$

其中：

$$\alpha_L = 72\det(\tilde{\mathbf{c}}_1, \mathbf{D}_L)\|\tilde{\mathbf{c}}_1\|^2 - 72\langle \tilde{\mathbf{c}}_1, \mathbf{d}_L\rangle\det(\tilde{\mathbf{c}}_1, \tilde{\mathbf{A}}_2)$$

$$\beta_L = -96\det(\tilde{\mathbf{c}}_1, \mathbf{d}_L)\|\tilde{\mathbf{c}}_1\|^2$$

$$\gamma_L = 27\det(\tilde{\mathbf{c}}_1, \mathbf{d}_L)\|\tilde{\mathbf{c}}_1\|^2 - 27\langle \tilde{\mathbf{c}}_1, \mathbf{d}_L\rangle\det(\tilde{\mathbf{c}}_1, \mathbf{d}_L)$$

**求解 $(w_{i-1}, v_i)$ 策略**：
代入线性关系 $v_i = \rho_i w_{i-1}$ 与盒约束 $0 < w_{i-1} \le 0.5,\; 0 < v_i \le 0.5$（即 $w_{i-1} \in (0,\, \min(0.5,\, 0.5/\rho_i)]$），在保证两侧 LMC 二次不等式成立的区间内选取**尽量大的 $w_{i-1}$**（较大的 $v_i, w_{i-1}$ 使混合过渡更平缓、$B''$ 更小，防止过尖突变）。

---

## 7. 边界与退化情形处理（开曲线与平点/共线点）

### 7.1 开曲线（Open Curves）虚拟控制点构造

对于只有 $k$ 个控制点 $\{\mathbf{p}_1, \dots, \mathbf{p}_k\}$ 的开曲线（$k \ge 3$），首尾点 $\mathbf{p}_1$ 和 $\mathbf{p}_k$ 缺少一侧邻接点。按论文 Section 4.4，在两端各追加一个虚拟控制点 $\mathbf{p}_0$ 和 $\mathbf{p}_{k+1}$ 以统一全局公式：

1. **几何对称/反射构造（推荐标准做法）**：
   - 将 $\mathbf{p}_2$ 关于过 $\mathbf{p}_1$ 且方向恰当的角平分线或直接利用外推弧构造 $\mathbf{p}_0$（常用简洁做法：取与 $\mathbf{p}_1\mathbf{p}_2$ 成对称角度或顺延切线方向的外推点，例如使 $\mathbf{p}_0$ 满足反射 $\mathbf{p}_0 = 2\mathbf{p}_1 - \mathbf{p}_2$ 会共线而退化为平点！因此若希望端点自然弯曲，可取经 $\mathbf{r}_2(t)$ 外推或基于前 3 点圆弧外推的虚拟点：令弦向量 $\mathbf{e}_1 = \mathbf{p}_2 - \mathbf{p}_1$，利用 $\mathbf{p}_1, \mathbf{p}_2, \mathbf{p}_3$ 的转向外推 $\mathbf{p}_0$，或直接将虚拟点置为顺延点以测试端点零曲率平点边界）。
   - 具体到本团队测试与实现，我们为开曲线数据集明确提供了推荐虚拟点或零曲率自然边界（见第 7.2 节）。

### 7.2 平点与共线点退化（Flat Points / Collinear Control Points）

当连续三点 $\mathbf{p}_{i-1}, \mathbf{p}_i, \mathbf{p}_{i+1}$ 共线（即 $\det(\mathbf{p}_i-\mathbf{p}_{i-1}, \mathbf{p}_{i+1}-\mathbf{p}_i) = 0$，如直边过渡或“平点”）时，$\mathbf{r}''_i(t_i) = \mathbf{0}$，此时参考圆锥退化。论文中的平点处理策略如下：
1. 切线方向直接取弦方向 $\mathbf{r}'_i = \mathbf{p}_{i+1}-\mathbf{p}_{i-1}$，且令 $\mathbf{r}''_i = \mathbf{0}$；
2. 强迫相邻控制点的 $F$-点精确落于平点邻边上：$\mathbf{f}_{i-1, 2} \in \mathbf{p}_{i-1}\mathbf{p}_i$ 与 $\mathbf{f}_{i+1, 0} \in \mathbf{p}_i\mathbf{p}_{i+1}$。将 $\tilde{\mathbf{F}}_{i-1}(u, a_{i-1})$ 与弦 $\mathbf{p}_{i-1}\mathbf{p}_i$ 求交，直接得闭式截断参数：
   $$u_{i-1, 2} = \frac{1 - t_{i-1}}{a_{i-1}} \implies \mathbf{f}_{i-1, 2} = \left(1 - \frac{1}{a_{i-1}}\right)\mathbf{p}_{i-1} + \frac{1}{a_{i-1}}\mathbf{p}_i$$
   $$u_{i+1, 0} = -\frac{t_{i+1}}{a_{i+1}} \implies \mathbf{f}_{i+1, 0} = \left(1 - \frac{1}{a_{i+1}}\right)\mathbf{p}_{i+1} + \frac{1}{a_{i+1}}\mathbf{p}_i$$
   为使 $\mathbf{f}_{i-1,2}, \mathbf{f}_{i+1,0}$ 严格落于开线段内部，需要满足缩放条件 **$a_{i-1}, a_{i+1} > 1$**；
3. 此时 $\det(\mathbf{F}'_i(s_i), \mathbf{f}_{i-1,2}-\mathbf{p}_i) = \det(\mathbf{F}'_i(s_i), \mathbf{f}_{i+1,0}-\mathbf{p}_i) = 0$，于是点 $\mathbf{p}_i$ 处两侧曲率自动满足 $\kappa_{\mathbf{C},i-1}(1) = \kappa_{\mathbf{C},i}(0) = 0$（零曲率 $G^2$ 平点过渡），混合参数可直接取 $v_i = w_{i-1} = 0.5$。

---

## 8. 面向编码实现的完整算法步骤（第 3 项交接规范）

第 3 项同学（Python 求解与绘制）可严格按如下 **6 步流水线**编写求解器：

```text
输入：控制点 P = [p_1, ..., p_k]，曲率参数 A = [a_1, ..., a_k] (默认全 1.0)，曲线是否闭合 closed
输出：每段曲线采样点 C_i(t) 及其解析/数值曲率 kappa_i(t)

Step 1: 边界预处理
  - 若 closed == True: 对所有索引采用 (idx % k) 循环访问。
  - 若 closed == False: 在首尾追加虚拟点 p_0, p_{k+1}（或由数据集提供的 virtual_points），内部点范围为 1..k。

Step 2: 求解每个顶点 i 的局部参考二次曲线 r_i(t)
  - 检测 (p_{i-1}, p_i, p_{i+1}) 是否近似共线（|det(p_i-p_{i-1}, p_{i+1}-p_i)| < 1e-10）。
  - 若不共线：构建第 3 节的三次方程，求唯一实根 t_i ∈ (0, 1)；
    计算 q_i, r'_i(t_i), r''_i(t_i)。
  - 若共线：标记 vertex i 为平点，切向量沿 p_{i+1}-p_{i-1}，二阶导数置 0。

Step 3: 确定凸域 Omega_i 内的截断参数 u_{i,0} < 0 与 u_{i,2} > 0
  - 对每条边 i (连接 p_i 与 p_{i+1})：
    * 由第 4.2 节，解 F_tilde_i(u, a_i) 与射线 l_3, l_4 的交点，取最小正根得 u_{i,2}^{max}；
      取 u_{i,2} = eta * u_{i,2}^{max}（推荐 eta = 0.6，确保在 Omega_i 内部且不与邻边过度挤压）。
    * 解 F_tilde_{i+1}(u, a_{i+1}) 与射线 l_1, l_2 的交点，取最大负根得 u_{i+1,0}^{min}；
      取 u_{i+1,0} = eta * u_{i+1,0}^{min}。
  - 由此算出每个顶点的 f_{i,0}, f_{i,2}, s_i = -u_{i,0}/(u_{i,2}-u_{i,0}), f_{i,1} 以及 F'_i(s_i), F''_i(s_i)。

Step 4: 局部求解每个顶点 i 处的混合参数 (w_{i-1}, v_i)
  - 若 vertex i 为平点：取 w_{i-1} = 0.5, v_i = 0.5。
  - 否则：
    * 按第 6.2 节计算比例 rho_i = v_i / w_{i-1}。
    * 上界 w_max = min(0.5, 0.5 / rho_i)。
    * 在区间 (0, w_max] 内结合第 6.3 节两个二次不等式求满足 LMC 的最大可行 w_{i-1}（可用二次根解析求交区间，或由 w_max 向下细分搜索），并令 v_i = rho_i * w_{i-1}。

Step 5: 混合函数 B_{v,w}(t) 求值
  - 给定 t ∈ [0, 1] 与 (v_i, w_i)：
    因 x(u) 在 [0, 1] 严格单调递增，用 5~8 次牛顿迭代（初值 u=t，导数 x'(u) 显式给出，若越界回退二分法）精确求 u = x^{-1}(t) 至 1e-12 精度；
    返回 B = 1 - 3u^2 + 2u^3。

Step 6: 曲线求值与曲率计算
  - 对每段 i 和采样 t ∈ [0, 1]：
    C_i(t) = F_i(s_i + (1-s_i)t) * B_i(t) + F_{i+1}(s_{i+1}t) * (1 - B_i(t))。
  - 一阶、二阶导数可通过隐函数求导 dB/dt = y'(u)/x'(u) 与 d^2B/dt^2 = (y''x' - x''y')/(x')^3 精确解析算出（无需数值差分），进而精确计算曲率 kappa_i(t)。
```

**隐函数解析求导补充（供 Step 6 直接精确算曲率）**：
由于 $x(u), y(u)$ 均为显式四次/三次多项式，$B'_i(t)$ 与 $B''_i(t)$ 可无误差地解析计算：

$$B'(t) = \frac{y'(u)}{x'(u)}, \qquad B''(t) = \frac{y''(u)x'(u) - x''(u)y'(u)}{\big(x'(u)\big)^3}$$

从而 $\mathbf{C}'_i(t)$ 与 $\mathbf{C}''_i(t)$ 可直接由 Leibniz 乘积法则解析给出：

$$\mathbf{C}'_i(t) = (\mathbf{G}_i^+)'(t) B_i(t) + (\mathbf{G}_{i+1}^-)'(t)(1-B_i(t)) + \big(\mathbf{G}_i^+(t) - \mathbf{G}_{i+1}^-(t)\big) B'_i(t)$$

$$\mathbf{C}''_i(t) = (\mathbf{G}_i^+)''(t) B_i(t) + (\mathbf{G}_{i+1}^-)''(t)(1-B_i(t)) + 2\big((\mathbf{G}_i^+)'(t) - (\mathbf{G}_{i+1}^-)'(t)\big) B'_i(t) + \big(\mathbf{G}_i^+(t) - \mathbf{G}_{i+1}^-(t)\big) B''_i(t)$$

---

## 9. 面向对比实验的曲率评估指标与 B 样条对照公式（第 4 项交接规范）

第 4 项同学需将本文方法（记为 **$G^2$-LMC Spline**）与**普通插值三次 B 样条（Cubic B-Spline Interpolation）**进行系统对比。建议统一使用以下数学基准与量化指标：

1. **普通三次 B 样条插值基线构造**：
   - 使用向心参数化（Centripetal）或弦长参数化（Chord-length）节点向量；
   - 求解三对角线性方程组得到控制顶点，使得均匀三次 $C^2$ B 样条严格插值同一组输入点 $\{\mathbf{p}_i\}_{i=1}^k$（闭合曲线使用周期三对角系统）。
   - 按同样公式 $\kappa(t) = \frac{\det(\gamma'(t), \gamma''(t))}{\|\gamma'(t)\|^3}$ 计算解析曲率。
2. **建议对比的核心量化指标**：
   - **曲率峰值定位准确率（Peak Alignment）**：统计 $|\kappa(t)|$ 所有局部极大值点所在位置，计算与控制点 $\mathbf{p}_i$ 的参数/弧长偏移距离。$G^2$-LMC 样条应严格实现 $0$ 偏移（极大值全在 $\mathbf{p}_i$），而普通三次 B 样条在非均匀采样或急转折处曲率峰值常常漂移至线段内部或产生多余伪极值（Extraneous Extrema）。
   - **多余曲率极值个数（Number of Extraneous Curvature Extrema）**：即落在非控制点处的 $|\kappa(t)|$ 局部极大值总数（越少说明轮廓越干净、无多余波纹）。
   - **局部支撑性验证（Local Support Error）**：仅移动单个控制点 $\mathbf{p}_m$（见数据集 `05_curvature_tuning_and_locality.json`，扰动中心点 $\mathbf{p}_5$），测量距离 $\mathbf{p}_m$ 三段之外的远端曲线段最大位移 $\max \|\mathbf{C}_{\text{new}} - \mathbf{C}_{\text{old}}\|$（因 $\mathbf{r}_i$ 依赖三邻点且顶点 $(w_{i-1}, v_i)$ 耦合相邻 $F$-点，扰动 $\mathbf{p}_m$ 仅影响 $\mathbf{C}_{m-3}\sim \mathbf{C}_{m+2}$ 共 6 个局部段，而 $\mathbf{C}_0, \mathbf{C}_1, \mathbf{C}_8, \mathbf{C}_9$ 等远端段位移严格为 $0$）；而全局求解的三次插值 B 样条会产生全局涟漪效应。
   - **衔接处 $G^2$ 连续误差**：$\max_i |\kappa_{\mathbf{C}, i-1}(1) - \kappa_{\mathbf{C}, i}(0)|$，验证理论连续性精度（应达机器精度 $\sim 10^{-12}$）。
   - **短长边相邻抗振荡性**：在数据集 `04_cad_cam_nonuniform.json` 上对比曲线是否出现过冲（Overshoot）或自交。
