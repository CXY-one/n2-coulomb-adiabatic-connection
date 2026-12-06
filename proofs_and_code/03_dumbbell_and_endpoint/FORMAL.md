# 双哑铃曲率证书的 Lean 范围

Lean 4.19.0 与 mathlib v4.19.0 已对独立工程执行 `lake --wfail build`。16 个主声明各附 `#print axioms`，全部仅含 `propext`、`Classical.choice` 和 `Quot.sound`。[源文件](lean/WuDumbbell/Certificate.lean) · [构建输出](results/lean-build.txt)

## 机器核验的结果

令 $K>0$ 为能量单位，$r_c>0$ 为耦合单位。减去共同的常数及线性能量后写作 $F(r_cz)=A+Bz+K G(z)$。只用六个节点 $z=0,1/2,1,3/2,2,3$，定义包络条件

$$\min(z,1)-e\le G(z)\le\min(z,c)+e.$$

端点差分为 $C_h(G)=G(3h)-3G(2h)+3G(h)-G(0)$。Lean 证明六个双边界蕴含 $C_{1/2}(G)\le c-3/2+8e$ 与 $C_1(G)\ge4-3c-8e$。当前解析构造达到 $e\le1/100$、$c\le5/4$，因此 $C_{1/2}\le-17/100$ 且 $C_1\ge17/100$。恢复单位将该余量乘以 $K$。此外，$c\le13/10$ 仍足以得到严格异号。

| 声明 | 核验内容 |
|---|---|
| `gradient_numerator_bound`、`gradient_quotient_bound` | $b^2(1-a^2)\le2(1-ab)$ 与非负分母下的商界。 |
| `paired_gradient_bound` | 将 $b$ 和 $-b$ 等权配对，平均的梯度乘子不超过 1，覆盖 $|a|,|b|\le1$。零分母使用 Lean 的实除法约定；连续证明另以截断和弱导数处理。 |
| `bridge_pi_budget`、`geometric_budgets` | $1.001\pi^2/8<5/4$，以及半径 $10^{-8}$ 对应的容量、二次泄漏项和库仑节点误差的有理预算。 |
| `localization_below_crossing`、`leakage_penalty` | 低于跨组阈值的态满足 $q\le(D-m)/(M-m)$；若同盒回混以 $-5K\sqrt q$ 进入动能下界，而库仑罚项为 $a q$，则额外损失至多 $25K^2/(4a)$。 |
| `envelope_from_sectors`、`envelope_from_physical_bounds` | 对两个正交扇区分别给下界，对两个同密度试探态分别给上界，推出共同的节点包络。后一个声明从带物理单位的两分支下界、几何误差和两条试探能量上界直接推出取最小值后的归一化包络。 |
| `envelope_cells`、`certified_signs`、`relaxed_signs` | 从六点包络传递到两个差分，保留全部八倍能量误差。 |
| `restore_units`、`scaled_cell`、`physical_cells`、`scaled_mixed_from_envelope` | 消去线性背景，恢复 $K$ 与 $r_c$，选同一 $\gamma=1/(1+3r_c)$ 把两个格子放入 $[0,1]$，并将两符号同时保留。 |

## 书面证明与输入

包络的几何起点、构造单粒子密度、所有 $H^1$ 态的支撑分解、带权 Poincaré 与回混下界、试探函数的 Sobolev 导数及边际、纯态与系综约束搜索、坐标缩放的幺正作用均见中文书面证明。`envelope_from_sectors` 的假设显示每个扇区需要提供的能量界；`scaled_mixed_from_envelope` 的假设显示需要验证哪些节点。[单哑铃谱隙与回混分析](GAP.md)

在 `lean/` 下执行 `lake exe cache get`、`lake --wfail build` 即可复现。Lake 配置固定 mathlib 的完整 git revision，并开启 `warningAsError`。

