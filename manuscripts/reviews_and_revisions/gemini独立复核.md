Analyzed README.md:L1-22
Analyzed main.tex:L1-52
Ran list workspace files
Analyzed weak.tex:L1-68
Analyzed hard.tex:L1-127
Analyzed geometry.tex:L1-30
Analyzed endpoint.tex:L1-74
Analyzed models.tex:L1-38
Analyzed references.tex:L1-11
Ran list wu_* proof and Lean files
Analyzed Weak.lean:L1-208
Analyzed Certificate.lean:L1-247
Analyzed FourSite.lean:L1-156
Analyzed Affine.lean:L1-174
Analyzed Ground.lean:L1-58
Analyzed CONTINUUM.md:L1-71
Analyzed FORMAL.md:L1-32
Analyzed FORMAL.md:L1-28
Analyzed PROOF.md:L1-51
Analyzed GAP.md:L1-105
Analyzed CERTIFICATE.md:L1-31
Analyzed B_ENDPOINT.md:L1-49
Analyzed SMOOTHNESS.md:L1-18
Analyzed NUMERICS.md:L1-42
Analyzed README.md:L1-114
Analyzed AFFINE.md:L1-46
Analyzed FINITE_DERIVATION.md:L1-33
Analyzed GHOST_BONDS.md:L1-47
Analyzed rational_certificate.py:L1-45
Analyzed lean-build.txt:L1-14
Analyzed lean-build.txt:L1-18
Analyzed lake-build.txt:L1-16
Ran verify double-dumbbell geometric bounds
Ran check B integral and boundary potential asymptotics
Analyzed WEAK.md:L1-33
Analyzed FOUR_WELLS.md:L1-53
Analyzed FISHER.md:L1-35
Ran verify Section 5 model algebra symbolically
Ran cross-check manuscript numbers against result JSONs

总体审核结论：**这篇手稿的数学论证整体非常扎实，三个核心定理（定理 2.1、定理 3.1、定理 4.1）的自然语言证明没有发现致命逻辑漏洞或实质性错误**，构造和泛函分析细节（热半群正性、带权 Poincaré 谱隙、同端双占回混界、Hilbert 值 Sobolev 范数强收敛、精确保边际试探态提升、共平移 Riesz 投影光滑性）都能经得起逐行推敲。

同时，审核发现了 **4 处可轻松修补的表述/自洽性小疏漏**，并需明确区分 **Lean 4 实际形式化的边界** 与 **定理本身的前提边界**。以下分模块给出详细审查意见。

---

### 一、Lean 4 形式化范围核对（是否证明了声称的命题）

三组 Lean 工程的公理日志均只依赖标准公理 `[propext, Classical.choice, Quot.sound]`，且定理声明**没有偷换概念或偷偷塞入强假设**，与手稿 [models.tex](file:///D:/Documents/ChatGPT/prove/wu_manuscript/sections/models.tex#L38) 及各 `FORMAL.md` 中的边界说明基本一致：

| Lean 工程                                                    | 实际形式化的精确命题                                         | 与手稿声明的对照                                             |
| ------------------------------------------------------------ | ------------------------------------------------------------ | ------------------------------------------------------------ |
| [FourSite.lean](file:///D:/Documents/ChatGPT/prove/wu_curvature/lean/WuCurvature/FourSite.lean) + [Ground.lean](file:///D:/Documents/ChatGPT/prove/wu_curvature/lean/WuCurvature/Ground.lean) | **端到端严格证明**：在全部 16 个有序构型的复对称单态空间中，直接从哈密顿量、固定格点密度 $n_a = 1/2$ 和 `sInf` 定义的 Levy 泛函出发，证明异站满足三维 $1/r$ 律、核满足 $U \succeq 4I$，并给出 $C_{1/8,1/8} \le -77/1000$ 与 $C_{1/4,1/8} \ge 49/1000$。 | **完全匹配**。因下界由无约束全局下界 `form_lower` 给出，对系综也自动成立。 |
| [Affine.lean](file:///D:/Documents/ChatGPT/prove/wu_curvature/lean/WuCurvature/Affine.lean) | **端到端严格证明**：在 6 维复单态空间与固定格点密度 $(1,1/2,1/2)$ 下，证明正半定对跃迁算符的精确 Levy 泛函为 $F_\lambda = \lambda - \lambda^2/4$，且在 $[0,1]$ 上 $W'_\lambda = -1/2, W''_\lambda = 0$。 | **完全匹配**。                                               |
| [Weak.lean](file:///D:/Documents/ChatGPT/prove/wu_continuum/lean/WuContinuum/Weak.lean) | **仅形式化了有限维矩阵代数部分**：对条件半正定 $U$、归一化 $\phi$、正能隙 $d_a > 0$，证明居中核 $C \succeq 0$、Cauchy 矩阵 $H_{ab}=1/(d_a+d_b) \succeq 0$、Schur 乘积定理、响应矩阵 $Y \succeq 0$，从而直接定义的微扰公式 $a_3 = \sum_{ij} C_{ij} Y_{ij}^2 = \operatorname{tr}[C(Y\circ Y)] \ge 0$。 | **基本匹配，有一处小措辞偏强**：Lean 证的是有限维 **非负性**（`0 ≤ a3`），且未形式化从 Levy 泛函展开到 $a_3$ 的微扰推导（这部分在 [FINITE_DERIVATION.md](file:///D:/Documents/ChatGPT/prove/wu_continuum/FINITE_DERIVATION.md) 中以自然语言给出）；正文 [models.tex](file:///D:/Documents/ChatGPT/prove/wu_manuscript/sections/models.tex#L38) 写的是“核验了有限维弱耦合公式的**正性**”，建议改为“**非负性**”更准确。 |
| [Certificate.lean](file:///D:/Documents/ChatGPT/prove/wu_dumbbell/lean/WuDumbbell/Certificate.lean) | **仅形式化了初等实代数与有理数算术链**：梯度商不等式、同端双占配方、$r=10^{-8}$ 的有理误差预算、从 6 节点包络推出 $\pm 17/100$ 异号差分，以及坐标缩放 $\gamma = 1/(1+3r)$ 把两格移入 $[0,1]$。 | **完全匹配**（正文已明确说明全空间形式估计、无穷维极限与端点势代表性由自然语言证明承担）。 |

---

### 二、自然语言核心证明逐项审查

#### 1. 定理 2.1：裸库仑弱耦合端点 $W''_0[n] > 0$（[weak.tex](file:///D:/Documents/ChatGPT/prove/wu_manuscript/sections/weak.tex)，[CONTINUUM.md](file:///D:/Documents/ChatGPT/prove/wu_continuum/CONTINUUM.md)）
逐行核验了从微扰展开到傅里叶严格正性的完整链条：
- **三阶系数恒等式**：由固定密度得出 $\dot\Psi \in \operatorname{ran}(Q\otimes Q)$ 和 $b = -j + \mathrm{const}$，将 $G = w + N(b)$ 居中得 $G - E'_0 = C$，再利用 $F'_\lambda = \langle\Psi_\lambda, w\Psi_\lambda\rangle$ 与 $N(b)$ 期望为常数、二阶方程中 $\langle\xi, N(\ddot v_0)\Phi\rangle = 0$ 以及归一化恒等式 $\langle\ddot\Psi, \Phi\rangle = -\|\xi\|_2^2$，精确推导得到 $F'''_0[n]/6 = \langle\xi, C\xi\rangle$，符号与系数 $6$ 均无误。
- **积分算符正性与热半群**：Hardy 界（常数 $4$ 与 $2$）、Sobolev 嵌入 $\phi \in L^2 \cap L^3 \implies q \in L^1 \cap L^{6/5}$、三维 HLS 指标 $6/5$ 全部精确。利用 $h$ 为实算符把 $(K_t \otimes K_t)S$ 对应到合同 $K_t S K_t$（若是复算符则会变成转置而非共轭转置，手稿已显式注明“$h$ 为实算符”），Bochner 积分在 $\mathfrak S_2$ 收敛，且 $\ker Y = P L^2 \implies \overline{\operatorname{ran} Y^{1/2}} = Q L^2$ 无误。
- **高斯正则化与严格正号**：反傅里叶变换 $\mathcal F^{-1}(4\pi |k|^{-2} e^{-\eta|k|^2})(z) = \operatorname{erf}(|z|/(2\sqrt\eta))/|z|$ 系数核验完全精确；利用 $Y^{1/2} \in \mathfrak S_4$ 与 Schatten Hölder 保证迹循环置换；固定 $\eta$ 后左端控制收敛（因 $\xi \in D(L) \subset H^1$ 使 $\int w|\xi|^2 < \infty$）、右端单调收敛均成立；最后用 $Q M_{b_k} Q = 0 \implies \operatorname{rank}(M_{b_k}) \le 2$ 与无原子 Lebesgue 空间上非零乘法算符无穷秩的矛盾排除等号，干净利落。

> **发现的小疏漏（#1，易修补）**：主稿 [weak.tex](file:///D:/Documents/ChatGPT/prove/wu_manuscript/sections/weak.tex#L5-L7) 对定理 2.1 的前提压缩得略紧，仅写了“实半有界薛定谔算符，其形式范数控制 $H^1(\mathbb R^3)$ 范数”以及“局域势与基态均可在形式意义下二次微分”。但在证明中实际用到两件事：
> 1. 用紧支撑测试函数识别 $b = -j + \mathrm{const}$ 需 $C_c^\infty(\mathbb R^3) \subset D(h^{1/2})$（即 $v_{0,+} \in L^1_{\rm loc}$），且要保证全体满足 $n_\Psi = n$ 的 $H^1(\mathbb R^6)$ 试探态都落入共同形式域（从而支路能量等于完整 Levy 泛函 $F_\lambda[n]$），需明确采用标准形式域 $H^1(\mathbb R^3) \cap L^2(v_{0,+}\,dx)$（这点在 [CONTINUUM.md](file:///D:/Documents/ChatGPT/prove/wu_continuum/CONTINUUM.md#L11) 里已写清楚，建议同步补入主稿定理 2.1 陈述中）。
> 2. “形式意义下二次微分”建议明确为：$\lambda \mapsto \Psi_\lambda$ 在双粒子形式域 $\mathcal V$ 中 $C^2$，且 $\lambda \mapsto v_\lambda$ 在单粒子形式算符空间 $\mathcal B(\mathcal V_1, \mathcal V_1^*)$ 中 $C^2$（这样 $\langle \xi, N(\ddot v_0)\Phi\rangle = 0$ 可由 $Q\mathcal V_1 \odot Q\mathcal V_1$ 在 $\operatorname{ran}(Q\otimes Q)\cap \mathcal V$ 中的稠密性直接推出）。

---

#### 2. 定理 3.1：不相交双哑铃的能量夹逼（[hard.tex](file:///D:/Documents/ChatGPT/prove/wu_manuscript/sections/hard.tex)，[PROOF.md](file:///D:/Documents/ChatGPT/prove/wu_dumbbell/PROOF.md)，[GAP.md](file:///D:/Documents/ChatGPT/prove/wu_dumbbell/GAP.md)，[CERTIFICATE.md](file:///D:/Documents/ChatGPT/prove/wu_dumbbell/CERTIFICATE.md)）
逐行核验了几何、辅助势、谱隙、试探态与全空间下界：
- **辅助势 $v = \Delta\phi_J/(2\phi_J)$ 与形式核**：因 $n_J$ 为三坐标乘积，$v = v_1 + v_2 + v_3$。外边界附近实算渐近为 $\phi''/\phi \sim c^2/t^4 \to +\infty$（横向 $c=1/4$，轴向 $c=1/2$），下有界且 $\int |v|n_J < \infty$、$\int vn = -T_W[n]$ 全部精确。对支撑在闭矩形内的 $H^1$ 函数且 $\int v_+|f|^2 < \infty$，用沿各面距离的边界截断 $\chi_\delta$ 配合边界 Hardy 不等式（其实单靠 $v_+ \sim t^{-4} \gg t^{-2}$ 也已足够！）可严格逼近到 $C_c^\infty(\Omega)$，因此双粒子分块能量恒等式对全体纯态和系综严格成立，且**不要求各单块保持固定边际**，避免了常见误区。
- **引理 3.2（单管带权 Poincaré 谱隙）**：$\mu$ 沿 $[0,1]$ 和 $[1,L]$ 向峰点 $1$ 确实均单调不降；$C_0 = (1+4r^2)/2$、横向方差常数 $r^2/2 < C_0$、积测度条件方差张量化以及 $1/2$ 动能系数全部精确。
- **试探态 $\Psi_X, \Psi_I$ 与 $\Delta T_{\rm sep}$**：$T_W[n] = \frac{1}{2}\int|\nabla\sqrt n|^2$ 的系数 $1/2$ 在全文完全一致；$J_u \le 2\varepsilon/[Z(1-2r)]$、$\Delta T_{\rm sep} \le \pi^2 J_u / 16$、正则化 $\sqrt{1-ab'+\tau}$ 的一致梯度界（且接触集上 $u' = 0$，无奇点）以及 $\Delta T_{\rm sep}/K < 5/4$ 全部经独立计算确认无误。
- **引理 3.3（同管双占回混下界）**：独立验算了 $\|P - P_c\| = \sqrt\eta$（两个秩 1 投影之差的算符范数确为 $\sqrt{1-|\langle\phi,p\rangle|^2}$）以及将 $\operatorname{ran}(Q_o)$ 分解为 5 个正交不变子空间后 $Q_o(P_{c,1}+P_{c,2})Q_o \le Q_o$，以及 $\langle P_1+P_2\rangle \le 1 + q + 4\sqrt{q(1-q)} + 2\sqrt\eta \le 1 + 5\sqrt q + 2\sqrt\eta$，**完全严密**。
- **几何距离与桥区库仑界**：所有三维距离上下界、$m_X, m, M, D_X, V_{\rm sep}$ 与最终包络误差 $0.00150088$、$0.00002436$ 均经数值/有理复核通过。

> **发现的小疏漏（#2，易修补）**：在 [hard.tex](file:///D:/Documents/ChatGPT/prove/wu_manuscript/sections/hard.tex#L25) 中，作者只论证了“$B \ge 1/2$ 在 $[-1/2,1/2]$ 上成立，$Z \ge r$”，这只能推出 $I_B := \int_{-1}^1 B(t)\,dt \ge 1/2$。但在后文 [hard.tex](file:///D:/Documents/ChatGPT/prove/wu_manuscript/sections/hard.tex#L114) 直接使用了 $\|n_b\|_\infty \le \varepsilon/r^3$。实际上 $n_b \le \frac{\varepsilon}{Z}\cdot \frac{1}{(r I_B)^2} \le \frac{\varepsilon}{2 I_B^3 r^3}$，该界成立需要 $2 I_B^3 \ge 1$（即 $I_B \ge 2^{-1/3} \approx 0.794$）。
> - **结论本身完全正确**（实算 $I_B = \int_{-1}^1 e^{-t^2/(1-t^2)}\,dt \approx 1.2069 > 1$，系数实际约为 $0.284 < 1$）；
> - 且即便只用 $I_B \ge 1/2$ 得到 $\|n_b\|_\infty \le 4\varepsilon/r^3$，代入球内外分裂也只给出 $(8\pi r + 3)\varepsilon/r^2 < 4\varepsilon/r^2 < 14\varepsilon/r^2$，**所有下游常数（$14\varepsilon/r^2$、$56\varepsilon/r^2$ 与最终余量 $\pm 17K/100$）都不受任何影响**。建议在正文补一句 $I_B \ge 1$ 的初等下界（或直接把 $\|n_b\|_\infty \le \varepsilon/r^3$ 放宽为 $4\varepsilon/r^3$），使证明完全自洽。

---

#### 3. 定理 4.1：有限光滑局域势的物理端点（[endpoint.tex](file:///D:/Documents/ChatGPT/prove/wu_manuscript/sections/endpoint.tex)，[B_ENDPOINT.md](file:///D:/Documents/ChatGPT/prove/wu_dumbbell/B_ENDPOINT.md)，[SMOOTHNESS.md](file:///D:/Documents/ChatGPT/prove/wu_dumbbell/SMOOTHNESS.md)）
这是最容易出现隐蔽泛函分析漏洞的部分，逐一重点核查了 6 个关键环节，结果**全部成立**：
1. **罚泛函 $\mathcal J_M$ 的极小者存在性与对称性**：利用谐振子紧预解式、截断谱投影 $P_R$ 配合正密度矩阵非对角块迹范数界 $\|P_R \Gamma Q_R\|_{\mathfrak S_1} \le \|P_R \Gamma^{1/2}\|_{\mathfrak S_2}\|\Gamma^{1/2} Q_R\|_{\mathfrak S_2} \le \sqrt{C/R}$ 推出能量子层在迹范数中相对紧；$D_k$ 正定且凸，群平均保持极小性与 $G$-不变性（对称群 $D_{2d}$ 确同时保持 $|x|^2$、偶函数 $b(x_3)$、径向高斯 $k$ 和目标密度 $n$）。
2. **Euler–Lagrange 变分不等式与纯态唯一性**：对 $\Gamma_M + t(\Gamma - \Gamma_M)$ 求右导数精确得到 $v_M(x) = |x|^2 + M^2 b(x_3) + 2M [k*(n_M - n)](x)$（系数 $2$ 经核验正确，且因 $\Gamma_M$ 先做了 $G$-平均，故 $v_M$ 自动 $G$-不变）；$k \in \mathcal S(\mathbb R^3)$ 与 $n_M - n \in L^1$ 保证 $b_M \in C_b^\infty(\mathbb R^3)$；$H_M$ 热半群由三维相对坐标库仑势的 Kato 类性质保证正性改善，基态简单、正、对称且 $G$-不变，从而强制 $\Gamma_M = |\Psi_M\rangle\langle\Psi_M|$。
3. **$\Psi_M \to \Psi_*$ 强 $H^1$ 收敛与 Hilbert 值 Sobolev 范数强收敛**：利用三个非负下半连续项之和达到精确上界 $E_*$ 推出梯度范数收敛，进而强 $H^1(\mathbb R^6)$ 收敛；对 $F_M(x) = \sqrt 2 \Psi_M(x,\cdot)$ 使用可分 Hilbert 空间正交基 + 标量 Stampacchia 零集导数性质，严格处理了 $\{F_* = 0\}$ 上单位方向向量可能振荡的难点，证得 $\sqrt{n_M} \to \sqrt n$ 强 $H^1(\mathbb R^3)$ 收敛。
4. **精确保持 $n_M$ 边际的提升试探态**：$w_A = \cos^2\theta, w_B = \sin^2\theta$ 满足 $\sqrt{w_J} \in W^{1,\infty}$ 且 $w_A(-s) = w_B(s)$；利用 $n_M$ 的 $G$-对称性精确得到 $\int m_{J,M} = 1$ 与 $\int m_{J,M} g_J = 0$，从而 $P_{\times,M}$ 和 $P_{\parallel,M}$ 的边际严格等于 $n_M/2$；由全局 Lipschitz 界 $c_J = \sqrt{1-g_J(x)g_J(y)} \in W^{1,\infty}(\mathbb R^6)$、张量积 $H^1$ 连续性及有限维向量欧氏范数强 $H^1$ 收敛，证得 $\sqrt{P_{\times,M}} \to \Psi_X$ 与 $\sqrt{P_{\parallel,M}} \to \Psi_I$ 在 $H^1(\mathbb R^6)$ 强收敛（其中 $n$ 及其配套的 $g_J, \Psi_X, \Psi_I$ 均对应定理 3.1 缩放后的尺度），经 Hardy 连续性给出全部 6 个节点上的上极限界。
5. **下极限界与反证抽取**：$n_M \to n$ 于 $L^1$ 给出两粒子概率的一致紧性，结合局部 Rellich 紧性与动能/库仑下半连续性得到 $F_\lambda[n] \le \liminf_M F_\lambda[n_M]$；对任意 $M \to \infty$ 序列抽子列后在有限 6 节点取上下极限，反证即得所有充分大有限 $M$ 均满足 $C_{0,h}[n_M] < 0 < C_{0,2h}[n_M]$。
6. **处处光滑且严格为正**：共平移 $U_t$ 保持相对坐标 $y-x$ 从而完全绕开电子-电子碰撞奇点，利用 $b_M \in C_b^\infty$ 得到 $t \mapsto H_t \in \mathcal B(\mathcal V, \mathcal V^*)$ 光滑、Lax–Milgram 与算符求逆光滑、Riesz 投影光滑（并由 $U_t$ 强连续与 $\langle U_0\Psi_M,\Psi_M\rangle = 1 > 0$ 无循环地确定正归一化符号），结合向量值 Sobolev 嵌入证得 $n_M \in C^\infty(\mathbb R^3)$；再于连通开集 $\{x \ne y\}$ 用椭圆正则性 + 强最大值原理（或 Harnack 不等式）得 $\psi > 0$，借连续性推出 $n_M(x) > 0$ 对所有 $x \in \mathbb R^3$ 成立。

> **发现的小疏漏（#3，表述微调）**：
> - 在 [endpoint.tex](file:///D:/Documents/ChatGPT/prove/wu_manuscript/sections/endpoint.tex#L40) 的 Hilbert 值 Sobolev 引理结尾，从“取逐点收敛子列”直接得出整列收敛，严格来说应补一句标准的“子列原理（任意子列均有进一步子列收敛到同一极限）”；
> - 在 [endpoint.tex](file:///D:/Documents/ChatGPT/prove/wu_manuscript/sections/endpoint.tex#L46-L54) 处，因第 14 行已把 $n$ 替换为“经缩放的紧支撑密度”，顺手提醒一句 $g_J$（及 $\Psi_X, \Psi_I$）亦采用同比例缩放版本，可读性会更好。

---

#### 4. 第 5 节模型对照与配套辅助证明（[models.tex](file:///D:/Documents/ChatGPT/prove/wu_manuscript/sections/models.tex)，[AFFINE.md](file:///D:/Documents/ChatGPT/prove/wu_curvature/AFFINE.md)，[wu_curvature/README.md](file:///D:/Documents/ChatGPT/prove/wu_curvature/README.md)）
用符号计算独立复算了手稿及配套文档中的显式代数公式，均准确无误：
- 四格点模型的零耦合展开精确为 $F_\lambda = -\frac{129}{256} + 5\lambda - \frac{34048}{257}\lambda^2 + \frac{76087296}{66049}\lambda^3 + O(\lambda^4)$，与 [models.tex](file:///D:/Documents/ChatGPT/prove/wu_manuscript/sections/models.tex#L20) 完全一致。
- 三格点零自能等边三角形凹例 $F_\lambda = \frac{1}{2}(\lambda - 2 - \sqrt{(\lambda-2)^2+32})$ 精确满足 $W''_\lambda = 48(\lambda-2)/((\lambda-2)^2+32)^{5/2} < 0$ 且 $a_3 = -1/486$。
- [AFFINE.md](file:///D:/Documents/ChatGPT/prove/wu_curvature/AFFINE.md#L31-L46) 中“连通非正跃迁 + 位置对角相互作用 + 严格正密度 $\implies$ 不存在非平凡区间仿射绝热连接”的自然语言证明（Perron–Frobenius $\to$ 严格凹对偶 $\to$ 全实轴实解析 + 全局 Lipschitz $\to$ 二次函数必退化为线性）逻辑严密无懈可击。
- 十轨道 FCI 部分（[models.tex](file:///D:/Documents/ChatGPT/prove/wu_manuscript/sections/models.tex#L24-L29)）诚实标注了其仅为双精度有限基组数值结果，未夸大为严格证明。

---

### 三、关于“猜想是否已被完全证明”的关键边界提醒

虽然上述证明本身逻辑成立，但在判断它是否解决了您关心的原始猜想时，有 **3 个实质边界** 务必注意（手稿在摘要与讨论中大多也已坦诚写明）：

1. **定理 2.1 是条件定理，且不能直接套用到定理 4.1 构造的 $n_*$ 上**：
   定理 2.1 假设了在 $\lambda = 0$ 处存在满足二次可微性的**正则固定密度分支**（即在 $0$ 附近可局部 $v$-表示且势与波函数沿分支 $C^2$）。对于定理 4.1 构造的物理密度 $n_* = n_M$，手稿只证明了它在 $\lambda = 1$ 是光滑局域势基态密度，**并未证明 $n_*$ 在 $\lambda = 0$ 附近存在正则固定密度分支**。因此目前还没有同时对**同一个三维连续物理密度**无条件证明“$W''_0 > 0$ 且 $C_{0,h} < 0 < C_{0,2h}$”。
2. **定理 4.1 使用的是无导数三阶差分混合类，且势是隐式存在性的**：
   - 异号三阶差分 $C_{0,h}[n_*] < 0 < C_{0,2h}[n_*]$ 严格排除了 $W_\lambda[n_*]$ 在 $[0,1]$ 上的全局凸性和全局凹性（若曲线 $C^3$，则必然蕴含 $W''_\lambda$ 变号）；但手稿**并未证明** $F_\lambda[n_*]$ 在整个 $[0,1]$ 上可微或 $v$-可表示。
   - 外势 $v_M(x) = |x|^2 + M^2 b(x_3) + 2M[k*(n_M-n)](x)$ 是通过隐式反馈项和“存在充分大的有限 $M$”给出的**纯存在性结果**，没有显式解析闭式势或显式阈值 $M_0$。
3. **小修补清单汇总**（如计划投稿或公开，建议顺手修订这 4 处）：
   - [weak.tex](file:///D:/Documents/ChatGPT/prove/wu_manuscript/sections/weak.tex#L6)：补明标准形式域 $H^1(\mathbb R^3)\cap L^2(v_{0,+}\,dx)$、$v_{0,+} \in L^1_{\rm loc}$，以及“形式意义下二次微分”对应的准确泛函空间。
   - [hard.tex](file:///D:/Documents/ChatGPT/prove/wu_manuscript/sections/hard.tex#L25) 与 [hard.tex](file:///D:/Documents/ChatGPT/prove/wu_manuscript/sections/hard.tex#L114)：补上 $I_B = \int_{-1}^1 B \ge 1$ 的一行初等下界（或改用 $\|n_b\|_\infty \le 4\varepsilon/r^3$），消除两处之间的微小衔接缺口。
   - [endpoint.tex](file:///D:/Documents/ChatGPT/prove/wu_manuscript/sections/endpoint.tex#L40) 与 [endpoint.tex](file:///D:/Documents/ChatGPT/prove/wu_manuscript/sections/endpoint.tex#L46)：补一句子列原理并注明 $g_J$ 随 $n$ 同比例缩放。
   - [models.tex](file:///D:/Documents/ChatGPT/prove/wu_manuscript/sections/models.tex#L38)：将“有限维弱耦合公式的**正性**”改为“**非负性**”，与 [Weak.lean](file:///D:/Documents/ChatGPT/prove/wu_continuum/lean/WuContinuum/Weak.lean#L191) 的 `0 ≤ a3 C Y` 保持完全一致。