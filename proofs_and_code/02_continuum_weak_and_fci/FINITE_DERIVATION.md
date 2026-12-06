# 两电子单态首个非平凡曲率系数的正性

令 `T` 是任意实对称单粒子矩阵。将产生目标密度的初始格点势并入 `T`。假设最低本征值 $e_0$ 为单根，归一化实本征矢 $u_0=\phi$ 每个分量非零。目标密度是 $n_i=2p_i$, $p_i=\phi_i^2$。单态的空间波函数是归一化对称阵 $\Psi_{ij}$，基态是 $\Phi_{ij}=\phi_i\phi_j$。两体相互作用在位置表象作用为 $(V\Psi)_{ij}=U_{ij}\Psi_{ij}$，$U$ 实对称。记 $F(\lambda)=\min_{\Psi\to n}\langle T_1+T_2+\lambda V\rangle$ 且 $a_3=[\lambda^3]F$。相同正则分支也给出系综约束搜索，因为它是含局域势哈密顿量的全局基态。

**命题（书面证明）。** 若 $z^TU z\ge0$ 对任意 $\sum_i z_i=0$ 成立，则 $a_3\ge0$，即 $W''(0)=6a_3\ge0$。特别地，任意非负（可非均匀）Hubbard 核、任意正半定格点密度核以及由三维电荷密度的有限裸库仑直接积分构成的格点核都满足此前提。格点核 $U\succeq0$ 和逐项两体能量 $U_{ij}\ge0$ 是两个不同条件，后者只保证有序对空间上的算符 $V$ 正半定。

### 固定密度分支

定义 $N(w)_{ij,ij}=w_i+w_j$ 和 $E(\lambda,v)=\lambda_{\min}(T_1+T_2+\lambda V+N(v))$。简单有隙本征值在原点附近实解析。对零常数规范的势空间（例如 $v_M=0$，使用前 $M-1$ 个密度），势响应二次型为

$$D_v^2 E[w,w]=-2\langle N(w)\Phi,R N(w)\Phi\rangle,$$

其中 $R$ 是 $(T_1+T_2-2e_0)$ 在基态正交补上的逆，在基态上取零。右侧为零强制 $N(w)\Phi\in\mathbb R\Phi$；将 $i=j$ 代入得到 $2w_i$ 对所有 $i$ 相同。因此去规范后的响应可逆。隐函数定理给出解析的 $v(\lambda)$ 使 $D_v E=n$；在该邻域 $F=E(\lambda,v(\lambda))-n\cdot v(\lambda)$。由Rayleigh原理，任一同密度态直接满足此值为全局下界，与密度匹配的基态达界。

用 $b=Up$，$m=p^TUp$，取 $v'(0)=-b$（相差常数等价）。设 $C_{ij}=U_{ij}-b_i-b_j+m$，则 $Cp=0$。对 $A=V+N(-b)$，$A-\langle A\rangle$ 在位置表象的对角元恰为 $C_{ij}$。源项 $(A-\langle A\rangle)\Phi=\mathrm{diag}(\phi)C\mathrm{diag}(\phi)$ 与每个单激发 $u_a\otimes\phi$、$\phi\otimes u_a$ 正交，而 $N(w)\Phi$ 只含基态和单激发。因此 $D^2 E[(1,-b),(0,w)]=0$，由响应可逆性，这正是维持密度的一阶势。

令 $G=E-n\cdot v$，$s=(1,v'(0))$。沿固定密度轨道，$D_vG=0$ 且 $D^2G[s,(0,w)]=0$。三阶链式法则中含 $v''$、$v'''$ 的项因这两个等式全部消失，故 $F'''(0)=D^3E[s,s,s]$。对直线扰动 $A$，将归一化投影到基态正交补的非简并 Rayleigh–Schrödinger 三阶公式写作

$$a_3=\langle Y,(A-\langle A\rangle)Y\rangle=\sum_{ij}C_{ij}Y_{ij}^2,\qquad Y=R(A-\langle A\rangle)\Phi.$$

例如用中间归一化 $\langle\Phi,\psi(\lambda)\rangle=1$ 作递推，即有 $\psi_1=-Y$、$\psi_2=R(A-\langle A\rangle)Y$、$a_3=\langle\Phi,A\psi_2\rangle$；这里的 $\psi$ 指直线扰动的本征矢。

### 三个正半定矩阵

设 $B=(u_1,\ldots,u_{M-1})$，$d_a=e_a-e_0>0$，$D=\mathrm{diag}(\phi)$。在有序双粒子本征基上缩减逆除以 $d_a+d_b$，且上述源项只含双激发。这给出

$$Y=B\left[(B^T D C D B)\circ K\right]B^T,\qquad K_{ab}=(d_a+d_b)^{-1}.$$

写 $P=I-\mathbf 1p^T$，则 $C=PUP^T$。由于 $\mathbf 1^TP^T=0$，条件正半定使 $C\succeq0$。又 $K_{ab}=\int_0^\infty e^{-d_a t}e^{-d_b t}\,dt$，所以 $K\succeq0$。Schur 乘积定理与合同变换先给出 $Y\succeq0$，继而给出 $Y\circ Y\succeq0$。最后 $a_3=\operatorname{tr}(C(Y\circ Y))\ge0$，因为两正半定实对称矩阵的迹内积非负。证毕。

### 结论边界

非简并、满支撑、相互作用在位置表象按格点对相乘，是本命题的明确条件。允许任意实对称跃迁、任意激发能简并及任意秩的条件正半定相互作用核。命题只确定弱耦合端点的符号；正文的四点模型表明该符号不能传播到整个 $[0,1]$。在一般两体算符中，交换、配对跃迁和其他非密度型相互作用需要分别处理。此处的推导为书面证明，机器核验范围见主报告。
