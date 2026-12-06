# 在完整连续态空间精确固定逐点密度的四阱试探族

**引理。** 取归一、严格正、光滑的单阱密度 $\rho_i$，$\sqrt{\rho_i}\in H^1(\mathbb R^3)$，以及对称联合概率表 $p_{ij}\ge0$、$\sum_jp_{ij}=q_i$、$\sum_iq_i=1$。置

$$P(x,y)=\sum_{ij}p_{ij}\rho_i(x)\rho_j(y),\qquad \Psi_p(x,y)=\sqrt{P(x,y)}.$$

该空间波函数归一且对称，乘上自旋单态给出合法费米态。无论权重怎样在给定行和内变化，逐点密度均为 $n(x)=2\sum_iq_i\rho_i(x)$。裸库仑期望精确等于 $\sum_{ij}p_{ij}D(\rho_i,\rho_j)$。写 $g_{ij}=\nabla_{x,y}\log[\rho_i(x)\rho_j(y)]$，$\pi_{ij}=p_{ij}\rho_i(x)\rho_j(y)/P(x,y)$。动能严格满足

$$T[\Psi_p]=2\sum_iq_i T[\sqrt{\rho_i}]-\tfrac18\int P\left(\sum_{ij}\pi_{ij}|g_{ij}|^2-\left|\sum_{ij}\pi_{ij}g_{ij}\right|^2\right)dxdy.$$

**证明。** 积分任一坐标直接给出边际和归一化。由 Fubini 得库仑期望。密度严格正，$\nabla\log P=\sum\pi_{ij}g_{ij}$。将 $\frac18\int P|\nabla\log P|^2$ 写成后验二阶矩减去条件方差。二阶矩积分等于 $2\sum_iq_i T[\sqrt{\rho_i}]$，由 Jensen 不等式，$\sqrt P$ 的两坐标动能有限。因此 $\Psi_p\in H^1(\mathbb R^6)$。对任意共同的局域外势，其期望 $\int vn$ 为常数。取 $p_{ij}=q_iq_j$ 即有 $\Psi=\sqrt{n/2}\otimes\sqrt{n/2}$，达到 $\lambda=0$ 时的精确动能下界，后者也可由逐坐标 Cauchy–Schwarz 对 $\nabla\sqrt{n/2}$ 直接推出。

## 三维高斯的计算

使用四阱 FCI 第一例相同的长度、坐标和 $s$ 指数，$L=0.8433667325$，$h=1.2$，$\alpha=3$。对无量纲四中心 $c_i$ 取 $\rho_i(r)=L^{-3}(2\alpha/\pi)^{3/2}\exp[-2\alpha|r/L-c_i|^2]$。目标取 $q_i=1/4$。这给出另一个明确的连续密度，与报告中 $\lambda=1$ 的 FCI 端点密度有别。$D,I,X$ 三类权重分别为同站、同组异站和跨组的**总**概率，每类内等分。

所有 $|c_i|^2=r_c^2=1+h^2/4$，记 $\bar c=\sum_{ij}\pi_{ij}c_i$。由两坐标交换对称与引理，

$$T=3\alpha/L^2-4\alpha^2/L^2\bigl(r_c^2-\mathbb E_P|\bar c|^2\bigr).$$

三个直接库仑积分是 $L^{-1}(2\sqrt{\alpha/\pi},\operatorname{erf}(2\sqrt\alpha)/2,\operatorname{erf}(d_X\sqrt\alpha)/d_X)$，$d_X=\sqrt{2+h^2}$。对混合权重而言，$\mathbb E_P|\bar c|^2$ 的被积式是线性向量的范数平方除以正线性函数，故试探泛函是凸的。脚本用固定参考测度 $m(x)m(y)dxdy$，$m=\sum\rho_i/4$，对每个坐标用张量积 Gauss–Hermite 积分。利用四中心对称，在参考混合测度中只需计算 $i=0$ 且 $j=0,1,2$ 的代表项。优化后用 $g\cdot p-\min_i g_i$ 检查离散凸问题的一阶最优性误差，其中 $g$ 是目标函数梯度。

| 每坐标 GH 阶数 | $C_{1/8,1/8}$ (Hartree) | $C_{1/4,1/8}$ (Hartree) | 五点最大一阶最优性误差 (Hartree) |
|---:|---:|---:|---:|
|4|0.00515507|0.00373817|$1.07\times10^{-6}$|
|6|0.00510042|0.00225538|$3.55\times10^{-7}$|
|8|0.00231892|0.00081516|$1.59\times10^{-6}$|
|9|0.00360994|0.00161373|$1.48\times10^{-7}$|
|10|0.00552859|0.00180817|$2.32\times10^{-7}$|

这次在四阱避交附近的五个耦合点没有观察到试探极小值的异号差分。改变阶数造成的差异远大于优化误差，上表数值没有区间舍入或积分余项证书。连续试探态的逐点密度恒等式与 Fisher 恒等式本身是严格结论。精确试探极小能只给出各耦合点的 Levy **上界**，此类单侧界的三阶差分不能约束完整 Levy 能量的曲率。若要因此推进反例，需要将试探能量和同一目标密度下的独立连续下界成对比较，还须证明所得密度在物理端点的代表性。

## 可复算脚本

从本目录运行 `python scripts/fisher_demo.py 4 6 8 9 10`，需要 NumPy 与 SciPy。六维张量积的工作内存随阶数的六次方增长。各阶数顺序执行。[独立脚本](scripts/fisher_demo.py)
