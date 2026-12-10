# 算法推导与公式整理

**论文**：Bowen Jiang, Renjie Chen (USTC), *"G² Interpolating Spline with Local Maximum Curvature"*, ACM Transactions on Graphics (SIGGRAPH Asia 2025), Vol. 44, No. 6, Article 229. DOI: `10.1145/3763316`

---

## 目录

1. [问题定义与符号表](#1-问题定义与符号表)
2. [曲率与局部极大曲率判据](#2-曲率与局部极大曲率判据)
3. [局部二次 Bézier 参考曲线与三次方程](#3-局部二次-bézier-参考曲线与三次方程)
4. [曲率参数化插值函数与凸可行域](#4-曲率参数化插值函数与凸可行域)
5. [四次 Bézier 混合函数与端点导数](#5-四次-bézier-混合函数与端点导数)
6. [混合样条构造、G2 连续性与 LMC 约束](#6-混合样条构造g2-连续性与-lmc-约束)
7. [边界与退化情形处理](#7-边界与退化情形处理)
8. [求解算法流程](#8-求解算法流程)
9. [对比实验指标](#9-对比实验指标)

---

## 1. 问题定义与符号表

给定有序离散控制点 $\mathbf{p}_i \in \mathbb{R}^2$ ( $i = 1, \dots, k$ ) 与局部曲率参数 $a_i > 0$ (默认 $a_i = 1$ )，构造分段参数曲线 $\mathbf{C}_i(t) : [0,1] \to \mathbb{R}^2$ 满足：

1. **精确插值**： $\mathbf{C}_i(0) = \mathbf{p}_i$ 且 $\mathbf{C}_i(1) = \mathbf{p}_{i+1}$ 。
2. **G² 连续**：在连接点 $\mathbf{p}_i$ 处切向一致且带符号曲率相等，即 $\kappa_{\mathbf{C}, i-1}(1) = \kappa_{\mathbf{C}, i}(0)$ 。
3. **局部最大曲率 (LMC)**：绝对曲率 $|\kappa(t)|$ 的局部极大值严格位于控制点 $\mathbf{p}_i$ 。
4. **紧支集与局部求解**：参数仅依赖局部三邻域闭式或低次方程，无全局优化。
5. **无尖点与无自交**：单段无尖点自交，相邻曲线段互不相交。

| 符号 | 含义 | 域 / 维度 |
| :--- | :--- | :--- |
| `p_i` | 第 `i` 个控制点（闭曲线按 `mod k` 循环） | 2D 向量 |
| `a_i` | 控制点 `p_i` 处的曲率调节因子（越大越尖锐） | 正实数 |
| `r_i(t)` | 过 `p_{i-1}, p_i, p_{i+1}` 的局部二次 Bézier 参考曲线 | `[0,1] -> R^2` |
| `t_i, q_i` | `r_i(t_i) = p_i` 处的曲率极值参数与中间 Bézier 控制点 | `t_i in (0,1)` |
| `F_tilde_i(u, a_i)` | 含曲率参数 `a_i` 的局部二次抛物线插值函数 | `u in [u_{i,0}, u_{i,2}]` |
| `f_{i,0}, f_{i,1}, f_{i,2}` | 规范化二次 Bézier 段 `F_i(tau)` 的三个控制点 | 2D 向量 |
| `s_i` | 满足 `F_i(s_i) = p_i` 的局部参数比例 | `-u_{i,0} / (u_{i,2} - u_{i,0})` |
| `Omega_i` | 相邻两点直角锥相交形成的凸四边形可行域 | 2D 凸集 |
| `B_{v,w}(t)` | 由 5 点四次 Bézier 曲线定义的单调递减混合函数 | `[0,1] -> [0,1]` |
| `C_i(t)` | 连接 `p_i` 与 `p_{i+1}` 的第 `i` 段最终样条 | `[0,1] -> R^2` |

---

## 2. 曲率与局部极大曲率判据

对正则平面曲线 $\gamma(t) = (x(t), y(t))^\top$ ，记二维叉积 $\det(\mathbf{u}, \mathbf{v}) = u_x v_y - u_y v_x$ 。带符号曲率及其一阶导数为：

$$
\kappa(t) = \frac{\det(\gamma'(t), \gamma''(t))}{\|\gamma'(t)\|^3}
$$

$$
\kappa'(t) = \frac{\det(\gamma'(t), \gamma'''(t))\,\|\gamma'(t)\|^2 - 3\,\langle \gamma'(t), \gamma''(t)\rangle\,\det(\gamma'(t), \gamma''(t))}{\|\gamma'(t)\|^5}
$$

由 $\frac{d}{dt}(\kappa^2(t)) = 2\kappa(t)\kappa'(t)$ ，绝对曲率 $|\kappa(t)|$ 在线段两端点取得局部极大值的充分条件为：

$$
\kappa_{\mathbf{C}, i}(0)\,\kappa'_{\mathbf{C}, i}(0) < 0 \quad (t = 0^+), \qquad \kappa_{\mathbf{C}, i}(1)\,\kappa'_{\mathbf{C}, i}(1) > 0 \quad (t = 1^-)
$$

---

## 3. 局部二次 Bézier 参考曲线与三次方程

对非共线三点 $(\mathbf{p}_{i-1}, \mathbf{p}_i, \mathbf{p}_{i+1})$ ，构造二次 Bézier 曲线：

$$
\mathbf{r}_i(t) = (1-t)^2 \mathbf{p}_{i-1} + 2t(1-t)\mathbf{q}_i + t^2 \mathbf{p}_{i+1}, \qquad t \in [0, 1]
$$

由 $\mathbf{r}_i(t_i) = \mathbf{p}_i$ 反解中间控制点：

$$
\mathbf{q}_i = \frac{\mathbf{p}_i - (1-t_i)^2 \mathbf{p}_{i-1} - t_i^2 \mathbf{p}_{i+1}}{2t_i(1-t_i)}
$$

因 $\mathbf{r}'''_i(t) \equiv \mathbf{0}$ ，曲率极值条件 $\kappa'_{\mathbf{r}_i}(t_i) = 0$ 等价于切向量与常加速向量正交：

$$
\langle \mathbf{r}'_i(t_i),\; \mathbf{r}''_i(t_i) \rangle = 0
$$

将端点展开式 $\mathbf{p}_{i-1}-\mathbf{p}_i = -t_i\mathbf{r}'_i(t_i) + \frac{1}{2}t_i^2\mathbf{r}''_i(t_i)$ 与 $\mathbf{p}_{i+1}-\mathbf{p}_i = (1-t_i)\mathbf{r}'_i(t_i) + \frac{1}{2}(1-t_i)^2\mathbf{r}''_i(t_i)$ 代入正交条件消去 $\mathbf{r}''_i$ ，得到关于 $t_i$ 的一元三次方程：

$$
\|\mathbf{p}_{i+1} - \mathbf{p}_{i-1}\|^2\, t_i^3 + 3\langle \mathbf{p}_{i+1} - \mathbf{p}_{i-1},\; \mathbf{p}_{i-1} - \mathbf{p}_i\rangle\, t_i^2 + \langle 3\mathbf{p}_{i-1} - 2\mathbf{p}_i - \mathbf{p}_{i+1},\; \mathbf{p}_{i-1} - \mathbf{p}_i\rangle\, t_i - \|\mathbf{p}_{i-1} - \mathbf{p}_i\|^2 = 0
$$

记左式为 $P_i(t)$ ，因 $P_i(0) = -\|\mathbf{p}_{i-1}-\mathbf{p}_i\|^2 < 0$ 且 $P_i(1) = \|\mathbf{p}_{i+1}-\mathbf{p}_i\|^2 > 0$ ，方程在 $(0,1)$ 内有唯一实根 $t_i$ 。

由 $\mathbf{r}'_i(t_i) \perp \mathbf{r}''_i(t_i)$ 立即有：
1. $\mathbf{p}_{i-1}, \mathbf{p}_{i+1}$ 位于切线 $\mathbf{r}'_i(t_i)$ 同侧，即 $\mathbf{r}''_i(t_i)$ 所指半平面。
2. 在正交标架 $\{\mathbf{r}'_i(t_i), \mathbf{r}''_i(t_i)\}$ 下 $\mathbf{p}_{i+1}-\mathbf{p}_i$ 坐标为 $(1-t_i, \frac{1}{2}(1-t_i)^2)$ ，两分量均为正；在 $\{-\mathbf{r}'_i(t_i), \mathbf{r}''_i(t_i)\}$ 下 $\mathbf{p}_{i-1}-\mathbf{p}_i$ 坐标为 $(t_i, \frac{1}{2}t_i^2)$ ，同样均为正。

---

## 4. 曲率参数化插值函数与凸可行域

### 4.1 曲率参数化抛物线

引入曲率调节参数 $a_i > 0$ ，定义局部二次曲线：

$$
\tilde{\mathbf{F}}_i(u, a_i) = \mathbf{p}_i + u\,\mathbf{r}'_i(t_i) + \frac{a_i}{2}\,u^2\,\mathbf{r}''_i(t_i), \qquad u \in [u_{i,0},\; u_{i,2}], \quad u_{i,0} < 0 < u_{i,2}
$$

在 $u = 0$ 处有 $\tilde{\mathbf{F}}'_i(0) = \mathbf{r}'_i(t_i)$ ， $\tilde{\mathbf{F}}''_i(0) = a_i\mathbf{r}''_i(t_i)$ ， $\tilde{\mathbf{F}}'''_i \equiv \mathbf{0}$ ，故：

$$
\kappa_{\tilde{\mathbf{F}}_i}(0) = a_i\,\kappa_{\mathbf{r}_i}(t_i), \qquad \kappa'_{\tilde{\mathbf{F}}_i}(0) = 0
$$

$a_i$ 按线性比例缩放 $\mathbf{p}_i$ 处曲率峰值，且对任意 $a_i > 0$ 自动满足正交极值条件。

### 4.2 凸四边形可行域与截断参数

在边 $\mathbf{p}_i \mathbf{p}_{i+1}$ 两端分别定义两个直角锥。起点向前直角锥 $\mathcal{K}_i^+$ (边界射线 $l_1, l_2$ ) 为：

$$
\mathcal{K}_i^+ = \left\{\mathbf{x} \in \mathbb{R}^2 \;\middle|\; \langle \mathbf{x} - \mathbf{p}_i,\, \mathbf{r}'_i(t_i)\rangle \ge 0 \;\land\; \langle \mathbf{x} - \mathbf{p}_i,\, \mathbf{r}''_i(t_i)\rangle \ge 0\right\}
$$

终点向后直角锥 $\mathcal{K}_{i+1}^-$ (边界射线 $l_3, l_4$ ) 为：

$$
\mathcal{K}_{i+1}^- = \left\{\mathbf{x} \in \mathbb{R}^2 \;\middle|\; \langle \mathbf{x} - \mathbf{p}_{i+1},\, -\mathbf{r}'_{i+1}(t_{i+1})\rangle \ge 0 \;\land\; \langle \mathbf{x} - \mathbf{p}_{i+1},\, \mathbf{r}''_{i+1}(t_{i+1})\rangle \ge 0\right\}
$$

交集 $\Omega_i = \mathcal{K}_i^+ \cap \mathcal{K}_{i+1}^-$ 恒包含线段 $\mathbf{p}_i \mathbf{p}_{i+1}$ ，为非空凸区域。

当 $u \ge 0$ 时 $\tilde{\mathbf{F}}_i(u, a_i) \in \mathcal{K}_i^+$ 自动成立，只需解二次不等式使 $\tilde{\mathbf{F}}_i(u_{i,2}, a_i) \in \mathcal{K}_{i+1}^-$ ：

$$
\langle \tilde{\mathbf{F}}_i(u, a_i) - \mathbf{p}_{i+1},\; -\mathbf{r}'_{i+1}(t_{i+1})\rangle \ge 0, \qquad \langle \tilde{\mathbf{F}}_i(u, a_i) - \mathbf{p}_{i+1},\; \mathbf{r}''_{i+1}(t_{i+1})\rangle \ge 0
$$

对称地，解二次不等式使 $\tilde{\mathbf{F}}_{i+1}(u_{i+1,0}, a_{i+1}) \in \mathcal{K}_i^+$ ：

$$
\langle \tilde{\mathbf{F}}_{i+1}(u, a_{i+1}) - \mathbf{p}_i,\; \mathbf{r}'_i(t_i)\rangle \ge 0, \qquad \langle \tilde{\mathbf{F}}_{i+1}(u, a_{i+1}) - \mathbf{p}_i,\; \mathbf{r}''_i(t_i)\rangle \ge 0
$$

求得最大可行界 $u_{i,2}^{\max} > 0$ 与 $u_{i+1,0}^{\min} < 0$ 后，按安全系数 $\eta \in (0, 1)$ 缩放 (默认 $\eta = 0.45$ )：

$$
u_{i,2} = \eta\,u_{i,2}^{\max}, \qquad u_{i+1,0} = \eta\,u_{i+1,0}^{\min}
$$

两段子弧及混合曲线 $\mathbf{C}_i(t)$ 完全落于 $\Omega_i$ 内，从而保证无尖点、无自交且相邻段不相交。

### 4.3 规范化为标准二次 Bézier 段

令端点 $\mathbf{f}_{i,0} = \tilde{\mathbf{F}}_i(u_{i,0}, a_i)$ ， $\mathbf{f}_{i,2} = \tilde{\mathbf{F}}_i(u_{i,2}, a_i)$ ，经仿射重参数化 $u(\tau) = u_{i,0} + (u_{i,2}-u_{i,0})\tau$ 得：

$$
\mathbf{F}_i(\tau) = (1-\tau)^2\mathbf{f}_{i,0} + 2\tau(1-\tau)\mathbf{f}_{i,1} + \tau^2\mathbf{f}_{i,2}, \qquad \tau \in [0, 1]
$$

插值参数与中间控制点为：

$$
s_i = \frac{-u_{i,0}}{u_{i,2} - u_{i,0}} \in (0, 1), \qquad \mathbf{f}_{i,1} = \frac{\mathbf{p}_i - (1-s_i)^2 \mathbf{f}_{i,0} - s_i^2 \mathbf{f}_{i,2}}{2(1-s_i)s_i}
$$

在 $\tau = s_i$ 处的导数为：

$$
\mathbf{F}'_i(s_i) = (u_{i,2}-u_{i,0})\mathbf{r}'_i(t_i), \qquad \mathbf{F}''_i(s_i) = a_i(u_{i,2}-u_{i,0})^2\mathbf{r}''_i(t_i)
$$

---

## 5. 四次 Bézier 混合函数与端点导数

取 5 个二维控制点定义四次 Bézier 曲线 ( $v, w \in (0, 0.5]$ )：

$$
\mathbf{b}_0 = (0,\, 1), \quad \mathbf{b}_1 = (v,\, 1), \quad \mathbf{b}_2 = (0.5,\, 0.5), \quad \mathbf{b}_3 = (1-w,\, 0), \quad \mathbf{b}_4 = (1,\, 0)
$$

展开坐标多项式：

$$
x(u) = 4v\,u(1-u)^3 + 3u^2(1-u)^2 + 4(1-w)\,u^3(1-u) + u^4
$$

$$
y(u) = (1-u)^4 + 4u(1-u)^3 + 3u^2(1-u)^2 = 1 - 3u^2 + 2u^3
$$

当 $v, w \in (0, 0.5]$ 时， $x'(u) > 0$ 且 $y'(u) = -6u(1-u) \le 0$ ，故混合函数定义为：

$$
B_{v,w}(t) = y\big(x^{-1}(t)\big) \in [0, 1]
$$

在 $[0, 1]$ 上光滑且严格单调递减。在 $u = 0$ 处展开 $x(u) = 4vu + (3 - 12v)u^2 + O(u^3)$ 并反演 $u(t)$ ，代入 $y(u)$ 及对称性 $B_{v,w}(t) = 1 - B_{w,v}(1-t)$ ，得端点 $0 \sim 3$ 阶导数：

$$
B_{v,w}(0) = 1, \quad B'_{v,w}(0) = 0, \quad B''_{v,w}(0) = -\frac{3}{8v^2}, \quad B'''_{v,w}(0) = \frac{27 - 96v}{64v^4}
$$

$$
B_{v,w}(1) = 0, \quad B'_{v,w}(1) = 0, \quad B''_{v,w}(1) = \frac{3}{8w^2}, \quad B'''_{v,w}(1) = \frac{27 - 96w}{64w^4}
$$

---

## 6. 混合样条构造、G2 连续性与 LMC 约束

### 6.1 混合表达式与端点导数

第 $i$ 段曲线定义为：

$$
\mathbf{C}_i(t) = \mathbf{F}_i\big(s_i + (1-s_i)t\big)\, B_i(t) + \mathbf{F}_{i+1}\big(s_{i+1}t\big)\,\big(1 - B_i(t)\big), \qquad B_i(t) = B_{v_i, w_i}(t)
$$

在点 $\mathbf{p}_i$ 右侧 (段 $i$ 的 $t = 0$ ) 求导：

$$
\mathbf{C}_i(0) = \mathbf{p}_i, \qquad \mathbf{C}'_i(0) = (1-s_i)\mathbf{F}'_i(s_i)
$$

$$
\mathbf{C}''_i(0) = (1-s_i)^2\mathbf{F}''_i(s_i) - \frac{3}{8v_i^2}\big(\mathbf{p}_i - \mathbf{f}_{i+1,0}\big)
$$

$$
\mathbf{C}'''_i(0) = -\frac{9}{8v_i^2}\Big((1-s_i)\mathbf{F}'_i(s_i) - s_{i+1}\mathbf{F}'_{i+1}(0)\Big) + \frac{27 - 96v_i}{64v_i^4}\big(\mathbf{p}_i - \mathbf{f}_{i+1,0}\big)
$$

在点 $\mathbf{p}_i$ 左侧 (段 $i-1$ 的 $t = 1$ ) 求导：

$$
\mathbf{C}_{i-1}(1) = \mathbf{p}_i, \qquad \mathbf{C}'_{i-1}(1) = s_i\mathbf{F}'_i(s_i)
$$

$$
\mathbf{C}''_{i-1}(1) = s_i^2\mathbf{F}''_i(s_i) + \frac{3}{8w_{i-1}^2}\big(\mathbf{f}_{i-1,2} - \mathbf{p}_i\big)
$$

$$
\mathbf{C}'''_{i-1}(1) = \frac{9}{8w_{i-1}^2}\Big((1-s_{i-1})\mathbf{F}'_{i-1}(1) - s_i\mathbf{F}'_i(s_i)\Big) + \frac{27 - 96w_{i-1}}{64w_{i-1}^4}\big(\mathbf{f}_{i-1,2} - \mathbf{p}_i\big)
$$

### 6.2 G² 连续的线性比例化简

$\mathbf{C}_{i-1}(1) = \mathbf{p}_i = \mathbf{C}_i(0)$ 且 $\mathbf{C}'_{i-1}(1), \mathbf{C}'_i(0)$ 同向共线，自动满足 G⁰ 与 G¹ 连续。左右极限曲率为：

$$
\kappa_{\mathbf{C}, i-1}(1) = \kappa_{\mathbf{F}_i}(s_i) + \frac{3}{8w_{i-1}^2\, s_i^2} \frac{\det\big(\mathbf{F}'_i(s_i),\; \mathbf{f}_{i-1,2} - \mathbf{p}_i\big)}{\|\mathbf{F}'_i(s_i)\|^3}
$$

$$
\kappa_{\mathbf{C}, i}(0) = \kappa_{\mathbf{F}_i}(s_i) + \frac{3}{8v_i^2\,(1-s_i)^2} \frac{\det\big(\mathbf{F}'_i(s_i),\; \mathbf{f}_{i+1,0} - \mathbf{p}_i\big)}{\|\mathbf{F}'_i(s_i)\|^3}
$$

两端基准曲率 $\kappa_{\mathbf{F}_i}(s_i)$ 抵消，且两个行列式同号。令 $\kappa_{\mathbf{C}, i-1}(1) = \kappa_{\mathbf{C}, i}(0)$ 并开正根，得到关于 $(w_{i-1}, v_i)$ 的线性比例关系：

$$
v_i = \rho_i\, w_{i-1}, \qquad \rho_i = \frac{s_i}{1-s_i}\sqrt{\frac{\det\big(\mathbf{F}'_i(s_i),\; \mathbf{f}_{i+1,0} - \mathbf{p}_i\big)}{\det\big(\mathbf{F}'_i(s_i),\; \mathbf{f}_{i-1,2} - \mathbf{p}_i\big)}} > 0
$$

### 6.3 LMC 约束化简为解耦二次不等式

在点 $\mathbf{p}_i$ 右侧，记 $\mathbf{c}_1 = (1-s_i)\mathbf{F}'_i(s_i)$ ， $\mathbf{A}_2 = (1-s_i)^2\mathbf{F}''_i(s_i)$ ， $\mathbf{d}_R = \mathbf{p}_i - \mathbf{f}_{i+1,0}$ ， $\mathbf{D}_R = \mathbf{c}_1 - s_{i+1}\mathbf{F}'_{i+1}(0)$ 。因 $\langle \mathbf{c}_1, \mathbf{A}_2\rangle = 0$ ，将 $\kappa_{\mathbf{C},i}(0)\kappa'_{\mathbf{C},i}(0) < 0$ 同乘 $64v_i^4 > 0$ ，化简为关于 $v_i$ 的二次不等式：

$$
\Big(64\det(\mathbf{c}_1, \mathbf{A}_2)v_i^2 - 24\det(\mathbf{c}_1, \mathbf{d}_R)\Big)\cdot \big(\alpha_R v_i^2 + \beta_R v_i + \gamma_R\big) < 0
$$

$$
\alpha_R = -72\det(\mathbf{c}_1, \mathbf{D}_R)\|\mathbf{c}_1\|^2 + 72\langle \mathbf{c}_1, \mathbf{d}_R\rangle\det(\mathbf{c}_1, \mathbf{A}_2)
$$

$$
\beta_R = -96\det(\mathbf{c}_1, \mathbf{d}_R)\|\mathbf{c}_1\|^2, \qquad \gamma_R = 27\det(\mathbf{c}_1, \mathbf{d}_R)\|\mathbf{c}_1\|^2 - 27\langle \mathbf{c}_1, \mathbf{d}_R\rangle\det(\mathbf{c}_1, \mathbf{d}_R)
$$

在点 $\mathbf{p}_i$ 左侧，记 $\tilde{\mathbf{c}}_1 = s_i\mathbf{F}'_i(s_i)$ ， $\tilde{\mathbf{A}}_2 = s_i^2\mathbf{F}''_i(s_i)$ ， $\mathbf{d}_L = \mathbf{f}_{i-1,2} - \mathbf{p}_i$ ， $\mathbf{D}_L = (1-s_{i-1})\mathbf{F}'_{i-1}(1) - \tilde{\mathbf{c}}_1$ 。条件 $\kappa_{\mathbf{C},i-1}(1)\kappa'_{\mathbf{C},i-1}(1) > 0$ 化简为关于 $w_{i-1}$ 的解耦二次不等式：

$$
\Big(64\det(\tilde{\mathbf{c}}_1, \tilde{\mathbf{A}}_2)w_{i-1}^2 + 24\det(\tilde{\mathbf{c}}_1, \mathbf{d}_L)\Big)\cdot \big(\alpha_L w_{i-1}^2 + \beta_L w_{i-1} + \gamma_L\big) > 0
$$

$$
\alpha_L = 72\det(\tilde{\mathbf{c}}_1, \mathbf{D}_L)\|\tilde{\mathbf{c}}_1\|^2 - 72\langle \tilde{\mathbf{c}}_1, \mathbf{d}_L\rangle\det(\tilde{\mathbf{c}}_1, \tilde{\mathbf{A}}_2)
$$

$$
\beta_L = -96\det(\tilde{\mathbf{c}}_1, \mathbf{d}_L)\|\tilde{\mathbf{c}}_1\|^2, \qquad \gamma_L = 27\det(\tilde{\mathbf{c}}_1, \mathbf{d}_L)\|\tilde{\mathbf{c}}_1\|^2 - 27\langle \tilde{\mathbf{c}}_1, \mathbf{d}_L\rangle\det(\tilde{\mathbf{c}}_1, \mathbf{d}_L)
$$

将 $v_i = \rho_i w_{i-1}$ 代入，在 $w_{i-1} \in (0,\, \min(0.5,\, 0.5/\rho_i)]$ 内取满足两侧不等式的最大可行 $w_{i-1}$ ，即得 $(w_{i-1}, v_i)$ 。

---

## 7. 边界与退化情形处理

### 7.1 开曲线虚拟控制点

对开曲线 $\{\mathbf{p}_1, \dots, \mathbf{p}_k\}$ ，在首尾追加虚拟控制点 $\mathbf{p}_0, \mathbf{p}_{k+1}$ 以统一局部参考帧构造（数据集已提供推荐虚拟点）。开放边界处的自由参数 $v_1$ 与 $w_{k-1}$ 仅需各自满足单侧端点 LMC 二次不等式。

### 7.2 共线平点

当连续三点 $\mathbf{p}_{i-1}, \mathbf{p}_i, \mathbf{p}_{i+1}$ 共线时， $\mathbf{r}''_i = \mathbf{0}$ ，参考锥退化。平点处理规则：
1. 取 $\mathbf{r}'_i = \mathbf{p}_{i+1}-\mathbf{p}_{i-1}$ 且 $\mathbf{r}''_i = \mathbf{0}$ 。
2. 将相邻非平点处的端点截断到平点邻边上（需满足 $a_{i-1}, a_{i+1} > 1$ ）：

$$
u_{i-1, 2} = \frac{1 - t_{i-1}}{a_{i-1}} \implies \mathbf{f}_{i-1, 2} = \left(1 - \frac{1}{a_{i-1}}\right)\mathbf{p}_{i-1} + \frac{1}{a_{i-1}}\mathbf{p}_i
$$

$$
u_{i+1, 0} = -\frac{t_{i+1}}{a_{i+1}} \implies \mathbf{f}_{i+1, 0} = \left(1 - \frac{1}{a_{i+1}}\right)\mathbf{p}_{i+1} + \frac{1}{a_{i+1}}\mathbf{p}_i
$$

3. 此时 $\kappa_{\mathbf{C},i-1}(1) = \kappa_{\mathbf{C},i}(0) = 0$ (零曲率 G² 平点过渡)，混合参数取 $v_i = w_{i-1} = 0.5$ 。

---

## 8. 求解算法流程

```text
Input:  P = [p_1, ..., p_k], A = [a_1, ..., a_k], closed (bool), virtual_points (optional)
Output: Segment positions C_i(t) and exact curvatures kappa_i(t)

1. 预处理：闭合曲线采用索引模 k 循环；开曲线补齐虚拟控制点 p_0, p_{k+1}。
2. 参考曲线 r_i：判断连续三点是否共线；非共线点求解第 3 节三次方程得 t_i in (0,1)，算 r'_i, r''_i。
3. 可行域截断：对每条边求解 F_tilde 与相邻直角锥边界射线的交点，按 eta = 0.45 缩放得 u_{i,0}, u_{i,2}
   （平点邻边采用第 7.2 节闭式公式）；计算 s_i, f_{i,0}, f_{i,1}, f_{i,2}。
4. 混合参数求解：在各顶点局部计算 rho_i，在 (0, min(0.5, 0.5/rho_i)] 中搜索满足第 6.3 节
   两侧 LMC 不等式的最大可行 w_{i-1}，并令 v_i = rho_i * w_{i-1}。
5. 混合函数求值：对 t in [0, 1]，用 Newton + 二分回退求解 x(u) = t，得 B = 1 - 3u^2 + 2u^3。
6. 曲线与曲率计算：按 C_i(t) 混合公式求点位，并用隐函数求导解析计算一、二阶导数与曲率。
```

**隐函数解析求导公式**：记 $\mathbf{G}_i^+(t) = \mathbf{F}_i(s_i + (1-s_i)t)$ ， $\mathbf{G}_{i+1}^-(t) = \mathbf{F}_{i+1}(s_{i+1}t)$ ，则：

$$
B'(t) = \frac{y'(u)}{x'(u)}, \qquad B''(t) = \frac{y''(u)x'(u) - x''(u)y'(u)}{\big(x'(u)\big)^3}
$$

$$
\mathbf{C}'_i(t) = (\mathbf{G}_i^+)'(t) B_i(t) + (\mathbf{G}_{i+1}^-)'(t)(1-B_i(t)) + \big(\mathbf{G}_i^+(t) - \mathbf{G}_{i+1}^-(t)\big) B'_i(t)
$$

$$
\mathbf{C}''_i(t) = (\mathbf{G}_i^+)''(t) B_i(t) + (\mathbf{G}_{i+1}^-)''(t)(1-B_i(t)) + 2\big((\mathbf{G}_i^+)'(t) - (\mathbf{G}_{i+1}^-)'(t)\big) B'_i(t) + \big(\mathbf{G}_i^+(t) - \mathbf{G}_{i+1}^-(t)\big) B''_i(t)
$$

---

## 9. 对比实验指标

- **对比基线**：向心参数化或弦长参数化均匀三次 C² 插值 B 样条（求解三对角或循环三对角线性方程组）。
- **核心评估指标**：
  1. **曲率峰值对齐度**：统计 $|\kappa(t)|$ 局部极大值与控制点 $\mathbf{p}_i$ 的位置偏差。
  2. **多余曲率极值个数**：统计非平点相邻段内部出现的伪极值总数（本方法应为 `0` ）。
  3. **G² 连续误差**： $\max_i |\kappa_{\mathbf{C}, i-1}(1) - \kappa_{\mathbf{C}, i}(0)|$ 。
  4. **紧支集局部支撑性**：在 `datasets/05_curvature_tuning_and_locality.json` 上扰动中心点 $\mathbf{p}_5$ (按 0-based 索引)，仅影响 $\mathbf{C}_2$ 至 $\mathbf{C}_7$ ，远端段 $\mathbf{C}_0, \mathbf{C}_1, \mathbf{C}_8, \mathbf{C}_9$ 位移严格为 `0` ，而三次插值 B 样条会产生全局波动。
  5. **非均匀邻边抗过冲性**：在长短边比例 1:8 的 `datasets/04_cad_cam_nonuniform.json` 上对比振荡与包络贴合度。
