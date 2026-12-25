# PC-1548 (Partial Result): PT Swap-Sign Bug Fix & Equilibration-Audited $D=3,4$ Edwards–Anderson Overlap Correlations

This repository documents a **partial result** for **PC-1548** (*Exactness of the longitudinal overlap exponent $\theta(q_{\mathrm{EA}}) = D - 2$ and renormalization of $\theta(q)$ below six dimensions*):

1. **Forensic bug discovery & fix:** All 8 original Monte Carlo shards contained a **2-line sign inversion in the Parallel Tempering (PT) swap criterion** (`solve.cpp` lines 380–382 and 390–392), accepting unfavorable swaps with probability 1 and pumping hot replicas to $T_{\min}$. This caused negative specific heat ($dE/dT < 0$) in $D=3$ ($L=8, 10$), collapsed $\langle q^2\rangle$ ($\approx 0.026$ at $D=3, L=16$), and swapped acceptance rates in $[0.80, 1.00]$.
2. **Exact validation:** Exact $2^{16} = 65{,}536$-state partition-function enumeration on $D=2, L=4$ proves the bug ($\max|\Delta E| = 0.30722$, $\max|\Delta\langle q^2\rangle| = 0.50850$) and verifies both the fixed scalar rule ($\max|\Delta E| = 0.00108$, $\max|\Delta\langle q^2\rangle| = 0.00251$) and the 64-bit bipartite checkerboard multispin rerun solver `solve_fixed.cpp` ($\max|\Delta E| = 0.00022$ averaged over 64 disorder samples).
3. **High-statistics rerun & equilibration audit:** Using `solve_fixed.cpp` (exact 53-bit independent `bern64` Bernoulli cascade + SWAR bit-plane counting), we reran all 7 $(D, L)$ configurations with $7.5\times\text{–}17\times$ longer PT trajectories and up to $2\times$ larger disorder ensembles ($8{,}192$ samples at $D=3, L=8$ and $D=4, L=4$; $4{,}096$ at $D=3, L=10, 12$ and $D=4, L=6$; $2{,}048$ at $D=3, L=16$ and $D=4, L=8$).
   - **Equilibrated ($|Q_4 - Q_1| < 1\sigma$):** $D=3, L=8, 10$ and $D=4, L=4, 6, 8$.
   - **Near-equilibrated ($Q_2\text{–}Q_4$ plateaued, $|Q_4 - Q_2| < 1.5\sigma$, mild $Q_1$ transient):** $D=3, L=12$.
   - **Explicitly segregated as under-equilibrated:** $D=3, L=16$ ($+19.8\sigma$ upward drift in $\langle q^2\rangle$ between production quarters $Q_1$ and $Q_4$).
4. **Key physics observations (partial result, finite sizes):**
   - Strictly positive specific heat across all 154 adjacent temperature pairs; all low-$T$ energies lie strictly above published ground-state energies ($e_0 = -1.7863(4)$ in 3D, Pál 1996; $e_0 = -2.095(1)$ in 4D, Hartmann 1999).
   - Binder cumulant crossings match published $T_c$ values: **$D=4$ ($L=6,8$): $T_{\mathrm{cross}} = 2.0206$** vs $2.03(3)$ (Marinari, Parisi, Zuliani 1999); **$D=3$ ($L=10,12$): $T_{\mathrm{cross}} = 1.1198$** vs $1.1019(29)$ (Baity-Jesi et al. 2013).
   - Naive single-$L$ chord-distance fits (`fit_theta_chord`) fail due to the periodic-BC global-overlap sum rule $\sum_{\mathbf{r}} G_q(\mathbf{r}) = 0$, which forces $G(L/2 \mid q \approx q_{\mathrm{EA}}) < 0$ and steepens the local slope at $r \to L/2$ (up to $18.5$ at $D=3, L=12$).
   - Effective fixed-aspect-ratio exponents at $|q| < 0.05$ (**statistical errors only**; the two distances $r = L/4$ and $r = L/2$ do **not** give one exponent — e.g. 4D $L = 4 \to 8$ gives $1.161(4)$ at $r = L/4$ [which is $r = 1$ at $L = 4$] vs $1.763(19)$ at $r = L/2$) are qualitatively above tree-level $\theta(0) = D - 4$ in a way **consistent with earlier published work (not claimed as a new finding)**:
     - **Published $q = 0$ benchmarks:** 3D $\theta(0) = 0.38(2)$ (`arXiv:1003.2569`, Eq. (19), citing Belletti et al. 2009; confirmed by Section 5 equilibrium $q=0$ data at $T = 0.703$, $\pm J$, $L \le 32$); 4D replicon exponent $\alpha \simeq 1.0$ (`arXiv:1312.7325`, global fit $1.06(6)$, integral est. $1.025(9)$, conservative $1.03(2)$; Gaussian couplings, non-equilibrium, $L = 30\text{–}70$).
     - $D=3$ ($L = 8\text{–}12$, tree level $-1$): single-$r$ $\theta_{\mathrm{eff}}(r=L/4,\, 8\to 12) = 0.620 \pm 0.022$, $\theta_{\mathrm{eff}}(r=L/2,\, 8\to 10) = 1.408 \pm 0.328$, $(8\to 12) = 1.130 \pm 0.205$, $(10\to 12) = 0.790 \pm 0.549$ ($8\to 10$ and $10\to 12$ agree within $0.97\sigma$); `arXiv:1003.2569` Eq. (54) difference estimator $G(L/4)-G(L/2)$ ($8\to 12$): $\theta_{\mathrm{diff}}^{\mathrm{eff}} = 0.555 \pm 0.035$ [bound $\pm 0.049$] at $T_0$ and $0.610 \pm 0.025$ [$\pm 0.035$] at $T_1$.
     - $D=4$ ($L = 4\text{–}8$, tree level $0$): single-$r$ $\theta_{\mathrm{eff}}(r=L/4,\, 4\to 8) = 1.161 \pm 0.004$ ($r_1 = 1$), $\theta_{\mathrm{eff}}(r=L/2,\, 4\to 6) = 1.847 \pm 0.019$, $(4\to 8) = 1.763 \pm 0.019$, $(6\to 8) = 1.645 \pm 0.051$; Eq. (54) difference estimator ($4\to 8$): $\theta_{\mathrm{diff}}^{\mathrm{eff}} = 0.922 \pm 0.008$ [bound $\pm 0.012$] at $T_0$ and $1.010 \pm 0.005$ [$\pm 0.008$] at $T_1$ (stat. errors only; bracketed bounds use $|e_{L/4}| + |e_{L/2}|$ since within-run covariance is not archived).
   - Differences from the published values reflect strong finite-size/periodic-BC sum-rule distortion on $L=4\text{–}8$ / $L=8\text{–}12$, short distances ($r=1\text{–}3$), small $T_0$ offsets, finite $|q| < 0.05$ bin width, and (in 4D vs `arXiv:1312.7325`) bimodal equilibrium PBC vs Gaussian non-equilibrium large-$L$ dynamics.
   - **What this does not resolve:** It does **not** establish the asymptotic $L \to \infty$ exponents $\theta(q_{\mathrm{EA}})$, $\theta(0 < q < q_{\mathrm{EA}})$, or $\theta(0)$, nor provide an analytic proof beyond tree level below $D=6$.

## Verification

Run the pure-stdlib verifier (checks SHA-256 digests, archived source bug/fix signatures, original 8-shard forensic audit, exact enumeration records, all thermodynamic/algebraic/equilibration/FSS invariants, `summary.json` agreement, and 7 fail-closed tamper tests):

```bash
bash verify.sh
```

See [proof.md](proof.md) for the complete mathematical derivation, bug proof, equilibration table, literature comparison, and limitations.
