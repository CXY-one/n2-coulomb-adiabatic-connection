# 可独立复算的有理余量

以下常数对应 [单管剖面与谱隙证明](GAP.md) 中的一族，选择 $r=10^{-8}$、$\varepsilon=r^3$。令 $L=1+2r$、$X=1/\sqrt3$、$I=1/2$、$d=X-I>1/14$。记 $R=\int_{-1}^1\mu^{-1}$，$C_0=(1+4r^2)/2$，$K=[2(\sqrt R/2+\sqrt{C_0})^2]^{-1}>0$。$K$ 是明确给出的谱隙下界。采样变量 $z=\lambda d/K$，以下只需要 $0\le z\le3$。故 $\lambda/K<42$（当 $z=0$ 亦成立）。各界仅用有理数和可通过平方检验的根号界。[精确算术脚本](scripts/rational_certificate.py)

**动能与质量。** 记 $I_B=\int_{-1}^1B(t)dt$。用 $e^{-a}\ge1-a$ 在 $[-2/3,2/3]$ 上积分，得 $I_B\ge8/3-\log5>1$。故每个横向密度因子不超过 $1/r$。$Z$ 为轴向密度的归一化常数，$Z\ge2rI_B>r$，两端盒外概率 $\eta\le2L\varepsilon/Z\le3r^2$。平桥 $|s|\le1-r$ 给 $R\ge 2(1-r)Z/\varepsilon\ge r/\varepsilon$，且 $R\le2Z/\varepsilon$。定义 $J_u=\int\mu|u'|^2$，光滑的过桥坡度满足 $J_u\le2\varepsilon/[Z(1-2r)]$。因此

$$ \frac{\Delta T_{\rm sep}}{K}\le\frac{\pi^2}{8}\frac{J_u}{2K}\le\frac{(22/7)^2}{8}\frac{(1+2r)^2}{1-2r}<\frac54. $$

这里 $J_u/(2K)\le(1-2r)^{-1}(1+2\sqrt{C_0/R})^2$。只用 $\pi<22/7$；数值计算另给出了真实分离动能与物理谱隙之比。

**库仑几何与桥。** 两管的 $x,y$ 坐标差分别不超过 $1+3r$，$z$ 坐标差不超过 $1+2r$。因此跨组库仑逐点至少 $m_X\ge X-3r$。单管直径至多 $2(1+3r)$，同组库仑逐点至少 $m=1/[2(1+3r)]\ge I-2r$。同一端盒内的库仑至少 $M=1/(2\sqrt3r)\ge1/(4r)$。全部端盒之间的跨组平均 $D_X$ 满足

$$ m_X\le D_X\le X+3r+4\eta. $$

对两只粒子均在端盒的事件，点间距至少 $\sqrt3(1-2r)$，核至多 $X+3r$。其余事件概率至多 $2\eta$，跨组核至多 $(1-2r)^{-1}<2$。这同时保证 $0<D_X-m<1$。

记 $n_b=n_A\mathbf1_{E^c}$，$E$ 为两端盒的并。密度上界为 $\|n_b\|_\infty\le\varepsilon/r^3$。按 $|x-y|<r$ 与补集分开，$\|w*n_b\|_\infty\le2\pi r^2\varepsilon/r^3+\eta/r\le14\varepsilon/r^2$，最后用了 $\eta\le 3\varepsilon/r$。同端概率在分离态中恰为零，异端盒上 $w\le1/(2-2r)\le I+2r$。把至少一个粒子在桥上的事件按两个坐标作并集上界，并用 $1-g(x)g(y)\le2$，得

$$ V_{\rm sep}\le I+2r+56\varepsilon/r^2. $$

**下包络。** 对任一 AA 块，如其能量低于 $\lambda D_X$（$\lambda>0$），同端双占概率满足 $q\le(D_X-m)/(M-m)\le8r$。谱估计遂给能量至少 $\lambda m+K(1-p)$，其中 $p=2\sqrt\eta+5\sqrt{8r}\le4r+15/10000$。AB 块的带权动能非负。连同 $\lambda=0$ 的精确值，在相同密度下确界上得到

$$F_\lambda\ge T_W[n]+\min\{\lambda m_X,\lambda m+(1-p)K\}.$$

两种同密度试探态给 $F_\lambda\le T_W[n]+\min(\lambda D_X,\Delta T_{\rm sep}+\lambda V_{\rm sep})$。置 $G(z)=(F_{Kz/d}-T_W[n]-(Kz/d)I)/K$，直接得到

$$\min(z,1)-1/100\le G(z)\le\min(z,5/4)+1/100,\qquad 0\le z\le 3.$$

下包络最多损失 $\max(126r,p+84r)\le0.00150088$。上包络最多损失 $42\max(3r+4\eta,2r+56\varepsilon/r^2)=0.00002436$。有限小数均作有理数解释。纯态和系综使用相同的上下界。[精确分数结果](results/rational_certificate.json)

**三阶差分。** 短格 $z=0,1/2,1,3/2$ 的上界为 $5/4-3/2+8/100=-17/100$，长格 $z=0,1,2,3$ 的下界为 $4-3(5/4)-8/100=17/100$。还原物理能量后乘以 $K$。这些是对完整约束搜索能量的界，独立于任何数值求积或轨道空间截断。

**原始尺度与压缩密度。** 对 $r=10^{-8}$、$\varepsilon=r^3$，有 $Z=2rI_B+\varepsilon(2+3r)$。从上面的 $R$ 双侧界和 $I_B\simeq1.20690032$，得到 $K\simeq4.14\times10^{-17}$ Hartree、原始短步长 $h=K/(2d)\simeq2.68\times10^{-16}$、长格终点 $6h\simeq1.61\times10^{-15}$。原始两格的绝对值保证下界 $0.17K$ 约为 $7.04\times10^{-18}$ Hartree。换成 $\gamma=(6h)^{-1}$ 的压缩密度后，两格步长为 $1/6,1/3$，保证下界为 $0.17\gamma^2K$。
