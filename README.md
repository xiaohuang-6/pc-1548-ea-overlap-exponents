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
   - Fixed-aspect-ratio finite-size scaling at $q \in [0, 0.05)$ shows positive, strictly decaying $G(r \mid q \approx 0)$ across all equilibrated sizes, strongly inconsistent with the naive tree-level exponent $\theta(0) = D - 4$ at these sizes:
     - $D=3$: $\theta_{\mathrm{FSS}}(r=L/4,\, L=8\to 12) = 0.620 \pm 0.022$; $\theta_{\mathrm{FSS}}(r=L/2,\, L=8\to 12) = 1.130 \pm 0.205$; $\theta_{\mathrm{FSS}}(r=L/2,\, L=10\to 12) = 0.790 \pm 0.549$ (tree level: $-1$).
     - $D=4$: $\theta_{\mathrm{FSS}}(r=L/4,\, L=4\to 8) = 1.161 \pm 0.004$; $\theta_{\mathrm{FSS}}(r=L/2,\, L=6\to 8) = 1.645 \pm 0.051$ (tree level: $0$).
   - **What this does not resolve:** It does **not** establish the asymptotic $L \to \infty$ exponents $\theta(q_{\mathrm{EA}})$, $\theta(0 < q < q_{\mathrm{EA}})$, or $\theta(0)$, nor provide an analytic proof beyond tree level below $D=6$.

## Verification

Run the pure-stdlib verifier (checks SHA-256 digests, archived source bug/fix signatures, original 8-shard forensic audit, exact enumeration records, all thermodynamic/algebraic/equilibration/FSS invariants, `summary.json` agreement, and 7 fail-closed tamper tests):

```bash
bash verify.sh
```

See [proof.md](proof.md) for the complete mathematical derivation, bug proof, equilibration table, literature comparison, and limitations.
