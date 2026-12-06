# 光滑局域端点势的基态边际

**引理。** 设 $v(x)=|x|^2+b(x)$，$b$ 为实 $C^\infty$ 函数，每一阶导数（包括零阶）有界。则普通三维裸库仑哈密顿量 $H=-\tfrac12(\Delta_x+\Delta_y)+v(x)+v(y)+|x-y|^{-1}$ 的双电子单态基态密度有处处严格正的 $C^\infty(\mathbb R^3)$ 代表元。对每个有限的势垒参数，罚势中紧支撑平滑墙和高斯卷积项均满足这个条件。各阶界可依赖势垒参数。

**共同形式域与简单性。** 取闭形式域 $\mathcal V=H^1(\mathbb R^6)\cap L^2((|x|^2+|y|^2)dxdy)$，配以加常数后的振子形式范数。沿相对坐标用 Hardy 不等式可得库仑势对动能无穷小形式有界。$b$ 有界，故 $H$ 半有界。$\mathcal V$ 到 $L^2$ 的嵌入紧，由有界区域上的 Rellich 定理和二阶矩控制尾部得到。最低本征值 $E$ 孤立。Schrödinger 热半群是正性改善的，可由 Feynman–Kac 表示看出：谐振势沿有限 Brownian 桥有有限积分，库仑项在相对三维坐标上为 Kato 势，其路径积分几乎处处有限。因此最低本征值简单且波函数 $\psi$ 有非负实归一代表。交换两个空间坐标保持 $H$ 和正归一化，故 $\psi$ 对称。

**沿共同平移的各阶正则性。** 记 $(U_t\psi)(x,y)=\psi(x+t,y+t)$，$t\in\mathbb R^3$。$H_t=U_t H U_t^*$ 与 $H$ 具有相同谱，且共同形式域为 $\mathcal V$。相对于 $H$，其差正好是乘法项

$$2t\cdot(x+y)+2|t|^2+b(x+t)-b(x)+b(y+t)-b(y).$$

线性坐标乘法是从 $\mathcal V$ 到 $L^2$ 的有界映射。各阶平移导数在 $b$ 项中按 $L^\infty$ 范数连续；这由更高一阶导数全局有界及 Taylor 公式得到。因此上式作为 $\mathcal V\to\mathcal V^*$ 的算符随 $t$ 为 $C^\infty$。对充分大的 $c$，$H_t+c:\mathcal V\to\mathcal V^*$ 在原点附近一致强制，Lax–Milgram 定理和有界可逆算符求逆映射的光滑性给出 $(H_t+c)^{-1}:\mathcal V^*\to\mathcal V$ 光滑。限制和嵌入到 $L^2$ 后仍然按算符范数光滑。对这个有界紧自伴逆算符，在 $(E+c)^{-1}$ 周围取一条与其余谱分离的圆，用 Riesz 积分得到 $C^\infty$ 投影 $P_t$。$P_t\psi/\|P_t\psi\|$ 在原点附近存在，与 $U_t\psi$ 相同：两者同属一维实基态空间，而内积 $\langle U_t\psi,\psi\rangle$ 为正。这证明 $t\mapsto U_t\psi$ 在 $L^2$ 内强 $C^\infty$。弱导数的平移刻画于是给出 $(\partial_x+\partial_y)^\alpha\psi\in L^2(\mathbb R^6)$ 对每个多重指标 $\alpha$ 成立。此方向保持相对坐标，故不会微分出裸库仑的碰撞奇性。

**边际。** 以 $s=x$、$u=y-x$ 写 $f(s,u)=\psi(s,s+u)$。变量变换 Jacobian 的绝对值为 1，故 $f\in H^m(\mathbb R^3_s;L^2(\mathbb R^3_u))$ 对所有 $m$ 成立。对任意 $k$ 取 $m>k+3/2$，在 $s$ 上 Fourier 反演并用 Cauchy–Schwarz 有 $\int |p|^k\|\widehat f(p,\cdot)\|_2 dp<\infty$。所以 $f$ 有以 $L^2_u$ 为值的 $C^k$ 代表元。取平方范数得到 $n(s)=2\|f(s,\cdot)\|_2^2$ 的 $C^\infty$ 代表元。

**每一点的严格正性。** 在碰撞对角线之外，系数局部光滑，椭圆内正则性给出光滑非负基态代表元。强最大值原理（或局部 Harnack 不等式）表明它在整个连通无碰撞区域都严格正。给定任意 $s_0$，选择 $y_0\ne s_0$，以 $(s_0,y_0)$ 为中心取小的闭乘积邻域，基态在该邻域内有统一正下界 $c_0$。对几乎处处的邻近 $s$，积分 $n(s)$ 至少为 $2c_0^2$ 乘第二个球的体积。刚证明的密度连续性将此界传给 $s_0$。自旋单态因子的范数为一，乘上该因子保持空间边际。

上文采用了闭形式摄动、Riesz 谱投影与 Schrödinger 半群的标准结果；一般背景见 Kato 的谱摄动专著和 Simon 的半群综述。谱投影的光滑性在本引理中直接由共同形式域及有界逆推出。[Kato, *Perturbation Theory for Linear Operators*](https://doi.org/10.1007/978-3-642-66282-9) · [Simon, *Schrödinger Semigroups*, Bull. AMS 7 (1982), 447–526](https://doi.org/10.1090/S0273-0979-1982-15041-8)

