# PC-1548 Audit, Bug Fix, Validation, and Finite-Size Overlap-Correlation Analysis

## 1. Posed Problem

Zero-field nearest-neighbor Edwards–Anderson (EA) Ising spin glass on $\mathbb{Z}^D$ ($D < 6$) below $T_c$ with i.i.d. symmetric bimodal bonds $J_{ij} = \pm 1$ and periodic boundary conditions. For two equilibrium replicas $(s^{(1)}, s^{(2)})$ under the same bonds, let $Q_x = s_x^{(1)} s_x^{(2)}$ and condition the spatially averaged overlap $q = N^{-1} \sum_x Q_x$ on a window around $q$ (thermodynamic limit before shrinking the window). For
$$G_q(\mathbf{r}) = \overline{\langle Q_0 Q_{\mathbf{r}}\rangle_q} - q^2 \sim A(q)\,|\mathbf{r}|^{-\theta(q)},$$
the open question asks whether the tree-level RSB exponents
$$\theta(q_{\mathrm{EA}}) = D - 2, \qquad \theta(0 < q < q_{\mathrm{EA}}) = D - 3, \qquad \theta(0) = D - 4$$
survive beyond tree level below six dimensions (in $D=3$: $1, 0, -1$; in $D=4$: $2, 1, 0$).

This submission is a **partial result**: it uncovers and fixes a fatal Parallel Tempering (PT) bug in the original 8-shard solver, validates the fixed algorithm against exact $2^{16}$-state enumeration, generates a high-statistics equilibration-audited $D=3,4$ dataset, and reports finite-size scaling bounds and estimator pitfalls. It does **not** prove the asymptotic $L \to \infty$ exponents.

---

## 2. Forensic Audit of the Original 8 Shards (`solve.cpp`)

All 8 original shards completed with zero non-finite floats (`nonfinite_floats = 0`, total wall-time `8289.6 s`), so a format-only check passes. Physics auditing immediately reveals severe non-equilibrium corruption:

| $(D, L)$ | Samples | $T_0 \to T_1$ | Orig $E(T_0) \to E(T_1)$ | Orig $\Delta E$ | Orig $\langle q^2\rangle(T_0) \to (T_1)$ | Orig $\Delta\langle q^2\rangle$ | Swap acc A |
|---|---:|---:|---:|---:|---:|---:|---:|
| $(3, 8)$ | 8,192 | $0.680 \to 0.802$ | $-1.70758 \to -1.72563$ | **$-0.01804$** | $0.10476 \to 0.14216$ | **$+0.03740$** | $[0.803, 0.981]$ |
| $(3, 10)$ | 4,096 | $0.710 \to 0.845$ | $-1.72617 \to -1.72972$ | **$-0.00355$** | $0.07867 \to 0.09638$ | **$+0.01772$** | $[0.802, 0.991]$ |
| $(3, 12)$ | 2,048 | $0.700 \to 0.832$ | $-1.72370 \to -1.72055$ | $+0.00314$ | $0.04878 \to 0.06080$ | **$+0.01202$** | $[0.808, 0.996]$ |
| $(3, 16)$ | 1,024 | $0.720 \to 0.854$ | $-1.72759 \to -1.72129$ | $+0.00630$ | $0.02604 \to 0.03037$ | **$+0.00433$** | $[0.806, 1.000]$ |
| $(4, 4)$ | 8,192 | $1.408 \to 1.600$ | $-1.86281 \to -1.75602$ | $+0.10679$ | $0.09215 \to 0.07667$ | $-0.01548$ | $[0.869, 0.972]$ |
| $(4, 6)$ | 3,072 | $1.421 \to 1.597$ | $-1.88774 \to -1.87856$ | $+0.00918$ | $0.04578 \to 0.05233$ | **$+0.00655$** | $[0.863, 0.995]$ |
| $(4, 8)$ | 1,024 | $1.431 \to 1.600$ | $-1.88066 \to -1.84681$ | $+0.03384$ | $0.02409 \to 0.02408$ | $-0.00001$ | $[0.874, 1.000]$ |

Negative specific heat ($\Delta E < 0$) appears directly in $D=3, L=8$ and $L=10$; $\langle q^2\rangle$ **increases** with temperature in all four $D=3$ runs and in $D=4, L=6$; and $\langle q^2\rangle$ collapses to $\sim 0.024\text{–}0.026$ at the largest sizes.

### Root Cause (`data/solve.cpp.gz`, lines 380–382 and 390–392)

Temperatures are ordered $T_0 < T_1 < \dots < T_{M-1}$, so $\beta_m > \beta_{m+1}$ and $dB = \beta_{m+1} - \beta_m < 0$. The exact Metropolis log-acceptance ratio for swapping replica $r_1$ at $\beta_m$ with replica $r_2$ at $\beta_{m+1}$ is:
$$\ln\frac{P_{\mathrm{new}}}{P_{\mathrm{old}}} = \big(-\beta_m E_{r_2} - \beta_{m+1} E_{r_1}\big) - \big(-\beta_m E_{r_1} - \beta_{m+1} E_{r_2}\big) = (\beta_{m+1} - \beta_m)(E_{r_2} - E_{r_1}) = dB\,(E_{r_2} - E_{r_1}) \equiv \delta.$$
Therefore exact detailed balance requires accepting with probability $\min(1, e^{+\delta})$:
```diff
- if (delta <= 0.0 || rng.uniform() < std::exp(-delta)) {
+ if (delta >= 0.0 || rng.uniform() < std::exp(delta)) {
```
The original code accepted with $\min(1, e^{-\delta})$, which equals $1$ whenever $E_{r_2} > E_{r_1}$ (i.e., whenever the hotter slot has higher energy), actively pumping hot configurations to $T_{\min}$ and cold configurations to $T_{\max}$. With even `meas_every = 4`, measurements always occurred immediately after even-parity swaps $(0,1),(2,3),\dots$, producing sawtooth temperature inversions across adjacent pairs. All 8 original shards are quarantined and summarized only in `data/orig_audit_summary.json`.

---

## 3. Exact Validation & Multispin Rerun Solver (`data/solve_fixed.cpp.gz`)

### 3.1 Exact $D=2, L=4$ Enumeration ($2^{16} = 65{,}536$ states)

On a single bimodal realization ($D=2, L=4, N=16$, 6 geometric temperatures $T \in [0.80, 2.50]$), exact enumeration of all $65{,}536$ spin configurations confirms (`data/exact_validation.json`):
- **Original inverted PT rule:** $\max|\Delta E| = 0.30722$ (at $T=2.50$, MC gives $-1.06521$ vs exact $-0.75799$), $\max|\Delta\langle q^2\rangle| = 0.50850$ (at $T=0.80$, MC gives $0.19605$ vs exact $0.70455$), with sawtooth oscillation between even and odd temperature indices.
- **Fixed PT rule (scalar):** $\max|\Delta E| = 0.00108$, $\max|\Delta\langle q^2\rangle| = 0.00251$ across all 6 temperatures.

### 3.2 `solve_fixed.cpp`: 64-Bit Bipartite Checkerboard Multispin Coding

To rerun the entire production suite with $7.5\times\text{–}17\times$ longer equilibration and production trajectories and full disorder ensembles, `solve_fixed.cpp` implements:
- Exact PT swap criterion `delta >= 0.0 || rng.uniform() < std::exp(delta)`.
- 64-bit bipartite checkerboard multispin coding (all production $L$ are even), with exact 53-bit independent MSB-first binary-expansion Bernoulli cascade (`bern64`, $p_k = p_1^k$, $p_1 = e^{-4\beta}$, zero cross-lane correlation) and branchless 8-bit SWAR accumulators for exact energy, $q$, $q_{\mathrm{link}}$, and axial correlations $C(r)$.
- Exact `D=2, L=4` 64-sample MSC enumeration test: $\max|\Delta E| = 0.00022$ across all 6 temperatures.
- Independent scalar-vs-MSC differential checks at $D=3, L=4, T=0.70$ (scalar 512 samples: $E=-1.72024, \langle q^2\rangle=0.57531, q_{\mathrm{link}}=0.66926$; MSC 128 samples: $E=-1.72818, \langle q^2\rangle=0.59178, q_{\mathrm{link}}=0.68139$) and $D=4, L=4, T=1.35$ (scalar 256 samples: $E=-1.94670, \langle q^2\rangle=0.29987, q_{\mathrm{link}}=0.44522$; MSC 128 samples: $E=-1.94788, \langle q^2\rangle=0.30654, q_{\mathrm{link}}=0.44794$).
- Batch-level raw sums for unbiased disorder-level jackknife error bars on pooled $G(r \mid q)$ and $\theta_{\mathrm{chord}}(q)$, both coarse (`NBINS_C = 10`) and fine (`NBINS_F = 20`, isolating $|q| \in [0, 0.05)$), full $T$-profiles, PT round-trip counts, and 5-window equilibration tracking (`late_equil`, `prod_Q1..Q4`).
- Note: a single-line draft typo in `sweep_msc_D3` (`flip = (~s2) | (~s1 & ~s0)` instead of `flip = ~s2`) was caught immediately on `--smoke` before any production run and corrected.

---

## 4. Production Rerun Results & Equilibration Audit (`data/results_fixed.json.gz`)

All 7 runs completed cleanly with `nonfinite = 0`, `dE_neg = 0` across all 154 adjacent temperature pairs, healthy swap acceptance rates in $[0.403, 0.801]$, machine-precision identity checks ($|C(1) - q_{\mathrm{link}}| \le 1.0 \times 10^{-10}$, $|G_{\mathrm{uncond}}(0) - (1 - \langle q^2\rangle)| \le 1.1 \times 10^{-16}$, histogram normalization error $\le 2.4 \times 10^{-11}$), and exact Cauchy–Schwarz moment compliance.

| $(D, L)$ | Samples | `equil` / `prod` | Mean RT | Swap A | $T_0$ | $E(T_0)$ | $\langle q^2\rangle(T_0)$ | $q_{\mathrm{link}}(T_0)$ | $g_q(T_0)$ | $Q_4{-}Q_1$ ($\sigma$) | Status |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| $(3, 8)$ | 8,192 | 25k / 50k | 1,143.4 | $[0.577, 0.795]$ | 0.6800 | $-1.76578(23)$ | $0.50686(159)$ | $0.67979(76)$ | $0.8785(13)$ | $0.01\sigma$ | **EQUILIBRATED** |
| $(3, 10)$ | 4,096 | 25k / 50k | 508.9 | $[0.534, 0.772]$ | 0.7101 | $-1.76622(21)$ | $0.46302(189)$ | $0.66734(79)$ | $0.8740(17)$ | $0.14\sigma$ | **EQUILIBRATED** |
| $(3, 12)$ | 4,096 | 25k / 50k | 257.2 | $[0.511, 0.751]$ | 0.7000 | $-1.76830(14)$ | $0.44428(220)$ | $0.66842(81)$ | $0.8733(20)$ | $3.05\sigma$ ($Q_4{-}Q_2=0.74\sigma$) | **NEAR-EQUIL ($Q_2\text{–}Q_4$)** |
| $(3, 16)$ | 2,048 | 20k / 40k | 49.1 | $[0.403, 0.674]$ | 0.7200 | $-1.76752(14)$ | $0.33377(313)$ | $0.63934(98)$ | $0.8025(45)$ | **$19.82\sigma$** | **SEGREGATED (UNDER-EQUIL)** |
| $(4, 4)$ | 8,192 | 20k / 40k | 2,411.2 | $[0.745, 0.801]$ | 1.4085 | $-1.93133(41)$ | $0.27112(108)$ | $0.42150(72)$ | $0.7614(18)$ | $0.10\sigma$ | **EQUILIBRATED** |
| $(4, 6)$ | 4,096 | 20k / 40k | 582.1 | $[0.604, 0.691]$ | 1.4209 | $-1.94940(27)$ | $0.22087(123)$ | $0.41257(69)$ | $0.7998(24)$ | $0.06\sigma$ | **EQUILIBRATED** |
| $(4, 8)$ | 2,048 | 15k / 30k | 118.4 | $[0.480, 0.589]$ | 1.4314 | $-1.95099(15)$ | $0.19846(132)$ | $0.40943(60)$ | $0.8308(29)$ | $0.09\sigma$ | **EQUILIBRATED** |

**Why $D=3, L=16$ is segregated:** Even with 49.1 mean PT round trips per sample (skewed toward faster disorder realizations), $\langle q^2\rangle(T=0.72)$ drifts monotonically upward through every window: `0.24543` (`late_equil`) $\to$ `0.29829` (`Q1`) $\to$ `0.32904` (`Q2`) $\to$ `0.34738` (`Q3`) $\to$ `0.36035` (`Q4`). It is excluded from all Binder-crossing and $\theta_{\mathrm{FSS}}$ conclusions below. In $D=3, L=12$, $\langle q^2\rangle$ shows a mild early transient (`0.42793` $\to$ `0.43993` $\to$ `0.44500` $\to$ `0.44556` $\to$ `0.44664`), plateauing within $0.74\sigma$ over $Q_2\text{–}Q_4$.

---

## 5. Literature Benchmarks & Overlap-Correlation Scaling

### 5.1 Ground-State Energies and Critical Temperatures
- **3D bimodal EA:** Ground-state energy $e_0 = -1.7863 \pm 0.0004$ (Pál, *Physica A* **223**, 283 [1996]; **233**, 60 [1996]); critical temperature $T_c = 1.1019(29)$ (Baity-Jesi et al. / Janus Collaboration, *Phys. Rev. B* **88**, 224416 [2013], `arXiv:1310.2910`). Our low-$T$ energies lie cleanly above $e_0$ ($-1.7658$ to $-1.7683$), and pairwise Binder crossings march toward $T_c$: $(L=8,10): T_{\mathrm{cross}}=1.0508$ ($g=0.7755$), $(8,12): 1.0734$ ($0.7664$), $(10,12): 1.1198$ ($0.7438$).
- **4D bimodal EA:** Ground-state energy $e_0 = -2.095(1)$ (Hartmann, `arXiv:cond-mat/9904296`); critical temperature $T_c = 2.03(3)$ (Marinari, Parisi, Zuliani, *J. Phys. A* **32**, 7447 [1999]). Our low-$T$ energies lie cleanly above $e_0$ ($-1.9313$ to $-1.9510$), and pairwise Binder crossings converge sharply to $T_c$: $(L=4,6): 1.9924$ ($g=0.4832$), $(4,8): 2.0084$ ($0.4722$), $(6,8): 2.0206$ ($0.4550$).

### 5.2 Finite-Size Sum Rule & Breakdown of Single-$L$ Chord Fits

In every configuration with fixed global overlap $q$, $(1/N)\sum_{\mathbf{r}} Q_0 Q_{\mathbf{r}} = q^2$ identically, implying the periodic-BC zero-mode sum rule $\sum_{\mathbf{r}} G_q(\mathbf{r}) = 0$. Consequently, near $q_{\mathrm{EA}}$ where short-range connected correlations are positive, $G_q(r)$ crosses zero and becomes **strictly negative** at $r = L/2$ in all equilibrated $D=3$ runs ($-0.00213$ at $L=8$, $-0.00159$ at $L=10$, $-0.00289$ at $L=12$). Even at $q \in [0, 0.05)$, local chord slopes $-d\ln G / d\ln d_{\mathrm{chord}}$ blow up steeply as $r \to L/2$:
- $D=3, L=12$: $(1{\to}2): 0.93,\; (2{\to}3): 1.80,\; (3{\to}4): 3.59,\; (4{\to}5): 8.28,\; (5{\to}6): 18.50$.
- $D=4, L=8$: $(1{\to}2): 1.66,\; (2{\to}3): 3.54,\; (3{\to}4): 6.73$.

Thus the original solver's single-$L$ `fit_theta_chord` estimator is dominated by finite-size boundary distortion and cannot measure asymptotic $\theta(q)$.

### 5.3 Fixed-Aspect-Ratio FSS at $q \in [0, 0.05)$ (Equilibrated / $Q_2\text{–}Q_4$ Sizes)

Evaluating $G(r = \alpha L \mid |q| < 0.05) \propto L^{-\theta_{\mathrm{FSS}}}$ suppresses $r/L$ shape distortion (subject to residual finite-$L$ corrections and small $T_0$ offsets between $L$ matching the original temperature-index schedule):

| $D$ | Tree $\theta(0)$ | $L_1 \to L_2$ | $r = L/4$: $\theta_{\mathrm{FSS}}$ ($G_1 \to G_2$) | $r = L/2$: $\theta_{\mathrm{FSS}}$ ($G_1 \to G_2$) | $T_0$ range |
|---|---:|---:|---:|---:|---:|
| 3 | $-1$ | $8 \to 10$ | — | $1.408 \pm 0.328$ ($0.02442 \to 0.01784$) | $0.680 \to 0.710$ |
| 3 | $-1$ | $8 \to 12$ | $0.620 \pm 0.022$ ($0.19304 \to 0.15011$) | $1.130 \pm 0.205$ ($0.02442 \to 0.01545$) | $0.680 \to 0.700$ |
| 3 | $-1$ | $10 \to 12$ | — | $0.790 \pm 0.549$ ($0.01784 \to 0.01545$) | $0.710 \to 0.700$ |
| 4 | $0$ | $4 \to 6$ | — | $1.847 \pm 0.019$ ($0.08988 \to 0.04250$) | $1.408 \to 1.421$ |
| 4 | $0$ | $4 \to 8$ | $1.161 \pm 0.004$ ($0.26017 \to 0.11635$) | $1.763 \pm 0.019$ ($0.08988 \to 0.02648$) | $1.408 \to 1.431$ |
| 4 | $0$ | $6 \to 8$ | — | $1.645 \pm 0.051$ ($0.04250 \to 0.02648$) | $1.421 \to 1.431$ |

Cross-check at the higher sub-$T_c$ target $T_1$ confirms the same behavior: $D=3$ ($L=8\to 12$, $T_1=0.802\to 0.832$) gives $\theta_{\mathrm{FSS}}(r=L/2) = 1.182 \pm 0.148$; $D=4$ ($L=6\to 8$, $T_1=1.597\to 1.600$) gives $1.769 \pm 0.035$. Meanwhile, at fixed $r = 2$, $G(2 \mid q \approx 0)$ is still increasing with $L$ ($D=3$: $0.19304 \to 0.24384 \to 0.27981$; $D=4$: $0.08988 \to 0.09219 \to 0.11635$), confirming strong pre-asymptotic finite-size convergence from below.

For $P(|q|)$ near zero, the probability density $\rho(|q| < 0.05)$ remains large and non-vanishing at all equilibrated sizes: $0.3093, 0.3304, 0.3721$ in $D=3$ ($L=8, 10, 12$) and $0.7000, 0.6756, 0.6330$ in $D=4$ ($L=4, 6, 8$).

### 5.4 Comparison to Published Work & Honest Scope

Contucci, Giardinà, Giberti, Parisi, and Vernia (*Phys. Rev. Lett.* **103**, 017201 [2009], `arXiv:0902.0594`) reported that fixed-$Q$ connected overlap-overlap correlations in the 3D EA model decay as power laws $\sim 1/x^\alpha$ with $\alpha$ independent of $Q$ for $0 \le |Q| < q_{\mathrm{EA}}$, and $\sim 1/x$ at $Q = q_{\mathrm{EA}}$. The broader finite-dimensional RSB vs. droplet context is reviewed in Marinari, Parisi, Ricci-Tersenghi, Ruiz-Lorenzo, and Zuliani (*J. Stat. Phys.* **98**, 973 [2000], `arXiv:cond-mat/9906076`), the Janus Collaboration (*J. Stat. Mech.* [2010] P06026, `arXiv:1003.2569`), and Ruiz-Lorenzo (`arXiv:2006.12930`).

**What this partial result adds:** (i) It identifies, proves via exact enumeration, and fixes the catastrophic PT swap-sign inversion in the original solver; (ii) it provides a verified, equilibration-audited, batch-jackknifed bimodal EA dataset in $D=3$ and $D=4$ reproducing published $T_c$ crossings and ground-state bounds; and (iii) it demonstrates quantitatively both the breakdown of single-$L$ chord fits under the global-overlap sum rule and that fixed-aspect-ratio $\theta_{\mathrm{FSS}}(q \approx 0)$ moves monotonically downward toward $\sim 0.6\text{–}0.8$ in $D=3$ ($L \le 12$) and $\sim 1.2\text{–}1.6$ in $D=4$ ($L \le 8$), qualitatively away from tree-level $D-4$ at accessible sizes.

**What this does not establish:** It does **not** determine asymptotic $L \to \infty$ values of $\theta(q_{\mathrm{EA}})$, $\theta(0 < q < q_{\mathrm{EA}})$, or $\theta(0)$. Near $q_{\mathrm{EA}}$, $q_{\mathrm{EA}}(L)$ itself shifts downward with increasing $L$ ($0.812 \to 0.787$ in 3D, $0.637 \to 0.537$ in 4D), biasing fixed-$q$ FSS upward, and $G(L/2 \mid q_{\mathrm{EA}}) < 0$ prevents direct positive power-law fitting. Resolving PC-1548 numerically requires much larger equilibrated lattices ($L \gg 16$ in 3D, $L \gg 8$ in 4D) at matched $T$ with explicit finite-size scaling of the periodic-BC zero-mode subtraction, or an analytic beyond-tree-level RG calculation.
