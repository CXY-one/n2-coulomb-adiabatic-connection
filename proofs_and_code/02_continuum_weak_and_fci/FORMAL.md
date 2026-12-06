# 有限格点弱耦合定理的 Lean 核验

对任意有限格点集和有限激发轨道指标集，Lean 从显式闭壳层微扰公式证明了

$$
a_3=\sum_{ij} C_{ij}Y_{ij}^2=\operatorname{tr}\big[C(Y\circ Y)\big]\ge0.
$$

令 $U$ 为实对称格点核，满足 $z^TUz\ge0$ 对所有 $\sum_i z_i=0$ 成立。令 $\sum_i\phi_i^2=1$、$p_i=\phi_i^2$，$B_{ia}$ 为实数，$d_a>0$。应用于真实单粒子哈密顿量时，$\phi$ 是满支撑、简单的基态，$B$ 为一组归一化实激发本征轨道，$d_a=e_a-e_0$。符号命题实际适用于任意实矩阵 $B$，且对归一化的 $\phi$ 无符号限制。[Lean 源码](lean/WuContinuum/Weak.lean)

| 已核验步骤 | Lean 声明 |
|---|---|
| 令 $P=I-p\mathbf1^T$，证明 $C=P^TUP\succeq0$、$Cp=0$，逐项展开 $C_{ij}=U_{ij}-(Up)_i-(Up)_j+p^TUp$ | `centered_psd`, `centered_mul_density`, `centered_entry` |
| 源矩阵 $S_{ij}=\phi_iC_{ij}\phi_j$ 且 $S\phi=0$，由对称性消除两条单激发通道 | `source_entry`, `source_ground_zero` |
| $K_{ab}=1/(d_a+d_b)$ 正半定，每个元素满足双激发能量分母方程 | `cauchy_psd`, `resolvent_entry` |
| 由有限 Gram 因子的张量积证明实 Schur 乘积定理 | `schur_psd` |
| 从激发轨道源得到 $Y=B[(B^TSB)\circ K]B^T$，证明 $Y\succeq0$ | `response_from_source`, `response_psd` |
| 双粒子三阶期望值等于矩阵迹且非负 | `coefficient_trace`, `weak_coefficient` |

Cauchy 核使用有限集合上的归纳证明。若枢轴为 $k$，则恒等式

$$
\frac1{d_i+d_j}=\frac{2d_k}{(d_i+d_k)(d_j+d_k)}+
\frac{(d_i-d_k)(d_j-d_k)}{(d_i+d_k)(d_j+d_k)(d_i+d_j)}
$$

把二次型分解为一个非负的平方及余核的二次型。第二项在第 $k$ 行、列均为零，因而可以删除该指标并归纳。激发能简并时这组除法仍有定义。Gram 表示由 mathlib 的实对称矩阵谱定理取得，Lean 证明中没有把 Cauchy 核、居中核或响应矩阵的正性作为额外前提。

**形式化起点与书面范围。** `a3` 定义为非简并固定密度微扰公式中的三阶期望值。Lean 包含其源、分母方程、响应波函数的能量本征坐标表达、矩阵迹恒等式与符号。有限维密度映射的解析隐函数论证、从 Levy 下确界求三次导数及其与该期望值的识别，见上一阶段 [固定密度分支证明](FINITE_DERIVATION.md)。单粒子哈密顿量的对角化以及纯态和系综的 Levy 泛函都不属于本 Lean 模块内的定义。正隙与正交激发轨道确保把形式化的代数定理应用于物理微扰坐标；一般矩阵 $B$ 的版本说明正交性在剩余符号证明里可以省去。

项目固定 Lean 4.19.0 与 mathlib v4.19.0。在 `lean/` 内可运行 `lake exe cache get`、`lake build`。实测 `lake --wfail build` 成功。12 个声明的 `#print axioms` 输出均仅包含 `propext`、`Classical.choice`、`Quot.sound`。[构建日志](results/lean-build.txt)

