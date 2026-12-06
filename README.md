# Curvature of the Density-Fixed Adiabatic Connection for Two-Electron Coulomb Systems

> **两电子库仑体系的固定密度绝热连接曲率：弱耦合严格正性与混合曲率物理密度的存在性**
>
> *Open-source research repository containing manuscripts, analytical proofs, reproducible Python scripts, multi-model audit logs, and Lean 4.19.0 formalizations.*
>
> **Contact:** `CAOXIANYUE2020@gmail.com` · **AI Assistance Note:** Proof exploration, Lean 4 formalization, manuscript drafting, and independent multi-model auditing were conducted with AI assistance (OpenAI Codex/GPT, Anthropic Claude, Google Gemini); exact machine-checked vs. analytical boundaries are tabulated below. Comments, corrections, and independent peer review are welcome.

---

## Core Results / 核心结论

For the minimal interacting closed shell of **two electrons ($N = 2$) in ordinary three-dimensional space $\mathbb{R}^3$** with bare Coulomb repulsion $w(x,y)=|x-y|^{-1}$ (pure-state Levy–Lieb and ensemble Lieb functionals coincide at $N=2$):

1. **Universal Weak-Coupling Strict Convexity (Theorem 2.1):**
   For any spin-singlet two-electron system with a simple isolated noninteracting ground state $\phi>0$ and a regular $C^2$ fixed-density branch at $\lambda=0$,
   $$W''_0[n] = F'''_0[n] > 0.$$
   This rules out negative weak-coupling seeds (and hence Wu's S19 weak-coupling scaling route to global concavity) for regular $N=2$ bare-Coulomb singlets.

2. **Existence of a Physical Mixed-Curvature Density (Theorems 3.1 & 4.1):**
   Global convexity nevertheless fails at $N=2$: there exists a smooth real local confining potential $v$ whose physical ($\lambda=1$) two-electron spin-singlet ground-state density $n_*\in C^\infty(\mathbb{R}^3)$ is **strictly positive everywhere** and yields strictly opposite-sign third forward differences on $[0,1]$:
   $$C_{0,h}[n_*] < 0 < C_{0,2h}[n_*] \qquad (h>0,\ 6h\le 1).$$
   Combined with Wu's convex $N=2$ realization, this proves the coexistence of distinct global curvature classes at $N=2$ and lowers the mixed-curvature bare-Coulomb particle threshold from $N=8$ to the physical minimum $N=2$.

---

## Repository Layout / 目录导航

```text
.
├── pdfs/                                        # Ready-to-read PDFs / 可直接阅读的成品 PDF
│   ├── N2_Coulomb_Curvature_Explainer_ZH.pdf    # 4-page Chinese overview / 五分钟中文导读（推荐先看）
│   ├── N2_Coulomb_Curvature_Readable_ZH.pdf     # 15-page readable Chinese manuscript / 高可读性中文审阅版
│   ├── N2_Coulomb_Curvature_Preprint_EN.pdf     # 15-page English ChemRxiv preprint / 英文预印本
│   └── N2_Coulomb_Curvature_Manuscript_ZH_Original.pdf  # Original revised 11-page Chinese draft
├── manuscripts/
│   ├── en_preprint/                             # English LaTeX source
│   ├── zh_readable/                             # Readable Chinese LaTeX source (unified notation, roadmaps)
│   ├── zh_explainer/                            # 4-page Chinese explainer LaTeX source
│   └── reviews_and_revisions/                   # Independent Claude / Gemini / GPT audit reports & revision log
└── proofs_and_code/
    ├── 01_lattice_and_affine/                   # 4-site 1/r mixed counterexample & 3-site affine class (Lean 4 + Python)
    ├── 02_continuum_weak_and_fci/               # Continuum W''_0>0 proof, finite-dim Lean 4, 10-orbital FCI
    └── 03_dumbbell_and_endpoint/                # Full-space H^1(R^6) dumbbell proof, Stage B endpoint, Lean 4 certificate
```

---

## Formal Verification Scope / Lean 4 核验边界

All three Lean projects pin **Lean 4.19.0** and **mathlib v4.19.0**, compile cleanly under `lake --wfail build` (zero warnings, zero `sorry`), and depend exclusively on the three standard axioms (`propext`, `Classical.choice`, `Quot.sound`):

| Component | Machine-checked in Lean 4 | Analytical / Numerical |
| :--- | :--- | :--- |
| **Theorem 2.1 (Weak coupling)** | `02_continuum_weak_and_fci/lean/WuContinuum/Weak.lean`: finite-dim $a_3=\operatorname{tr}[C(Y\circ Y)]\ge 0$ (12 axiom reports) | Continuum form domains, heat semigroup, Fourier limit, strict $W''_0>0$ |
| **Theorem 3.1 (Disjoint dumbbells)** | `03_dumbbell_and_endpoint/lean/WuDumbbell/Certificate.lean`: gradient nonsingularity, leakage penalty, rational budgets, $\pm 17/100$ differences & scaling (16 axiom reports) | Full-space $H^1(\mathbb{R}^6)$ blocks, boundary Hardy core, weighted Poincaré gap, projection compression, 3D Coulomb bounds |
| **Theorem 4.1 (Physical endpoint)** | None (0% formalized) | Gaussian-kernel penalized minimizer, strong $H^1$ convergence $\sqrt{n_M}\to\sqrt{n}$, fixed-$n_M$ trial lifts, $C^\infty$ positivity |
| **Discrete lattice models** | `01_lattice_and_affine/lean/WuCurvature/`: **100% end-to-end** from full complex singlet constrained search for 4-site $1/r$ mixed class & 3-site exact affine class (11 axiom reports) | Position-diagonal affine impossibility; 10-orbital FCI benchmark (double precision) |

---

## Reproduction / 复现命令

### Lean 4 Projects (requires `elan` / Lean 4.19.0)
```bash
# 1. Four-site 1/r counterexample & three-site exact affine class
cd proofs_and_code/01_lattice_and_affine/lean && lake exe cache get && lake --wfail build

# 2. Finite-dimensional weak-coupling positivity theorem
cd proofs_and_code/02_continuum_weak_and_fci/lean && lake exe cache get && lake --wfail build

# 3. Disjoint-dumbbell algebraic certificate & coordinate scaling
cd proofs_and_code/03_dumbbell_and_endpoint/lean && lake exe cache get && lake --wfail build
```

### Python Verification Scripts (Python 3.10+, `numpy`, `scipy`, `sympy`)
```bash
python proofs_and_code/01_lattice_and_affine/scripts/verify_four_site.py
python proofs_and_code/03_dumbbell_and_endpoint/scripts/rational_certificate.py
python proofs_and_code/03_dumbbell_and_endpoint/scripts/profile_numeric.py
```

### Recompile Manuscripts (requires `tectonic` or `xelatex`)
```bash
cd manuscripts/en_preprint && tectonic main.tex
cd manuscripts/zh_readable && tectonic main_zh.tex
cd manuscripts/zh_explainer && tectonic explainer_zh.tex
```
