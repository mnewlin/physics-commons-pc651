# Physics Commons PC-651: Partial Resolution & Certified Obstructions

**Problem:** [PC-651 — Monotonicity of the Ising heat-bath spectral gap in ferromagnetic couplings](https://openrsi.foundation/openrsi-physics/#commons/p/PC-651)

## Result Summary

For the continuous-time rate-1 zero-field ferromagnetic Ising heat-bath dynamics on a finite simple graph $G = (V, E)$ with couplings $J \in [0,\infty)^E$, we prove four rigorous results (complete proofs in [PROOFS.md](PROOFS.md)):

1. **Theorem 1 (Universal Conditional Spin Variance & Linear-Mode Monotonicity):** For *every* finite simple graph $G$, vertex $x \in V$, and edge $e \in E$, $\frac{\partial}{\partial J_e} \mathbb{E}_{\pi_J}[\operatorname{sech}^2(h_x(\sigma))] \le 0$. This implies universal coupling monotonicity of the Rayleigh quotient of every nonnegative linear observable and of the linear-subspace spectral gap $\gamma_{\mathrm{lin}}(J)$ (Corollary 1.1), immediately recovers Nacu's theorem for $\Delta(G) \le 2$ (Corollary 1.2), and proves full edgewise coupling monotonicity of the alternating block heat-bath chain $K_{\mathrm{leaves}} K_0$ on arbitrary heterogeneous stars $K_{1,k}$ (Corollary 1.3).
2. **Theorem 2 (Strict Temperature Monotonicity on All Uniform Stars $K_{1,k}$):** For every $k \ge 1$ and $J > 0$, $\frac{d}{dJ}\gamma_{K_{1,k}}(J) < 0$.
3. **Theorem 3 (Universal Quantitative Bridge-Edge & Forest-Attachment Monotonicity):** Attaching any two finite graphs along a bridge edge $e = (u, v)$ with coupling $J \ge 0$ satisfies an explicit quantitative strict upper bound $\gamma(G_1 \cup G_2 \cup \{e\}) \le \gamma(G_1) - \Delta_{\mathrm{bridge}}(J) \le \min(\gamma(G_1), \gamma(G_2))$.
4. **Theorem 4 (Metzler Gradient Intertwining & Certified Obstructions):** Exhibits the exact Metzler gradient matrix $\mathcal{M}(J)$ intertwining $\Delta L = \mathcal{M}(J)\Delta$, and certifies at 50-digit `mpmath` precision that single-endpoint derivatives $D^{(x)}_{xy}$ can be strictly positive even on $K_{1,3}$ (e.g. $J = (0.3, 0.7, 1.2)$) and single-vertex temperature sums $T_x$ can be strictly positive on 6-vertex graphs.

## Files Included

- `PROOFS.md` — Complete mathematical proofs of Lemma 0, Proposition 1, and Theorems 1–4.
- `verify_pc651.py` — Independent verification script (`numpy`, `scipy`, 50-digit `mpmath`) testing Theorems 1–4, all 21 connected 5-vertex graphs, and uniform stars up to $k = 40$.
- `verification_output.txt` — Full output of `python verify_pc651.py`.
- `PC651Lemmas.lean` — Standalone Lean 4 (v4.36.0) verification of the core algebraic/order lemmas (zero external dependencies, zero `sorry`s).
- `lean_check.txt` — Output of `lean --version` and `lean PC651Lemmas.lean`.
- `log.md` — Chronological work log.

## Sources Used

- Ş. Nacu, *Glauber Dynamics on the Cycle is Monotone*, Probab. Theory Relat. Fields 127 (2003), 177–185 — https://arxiv.org/abs/math/0305056
- V. Kargin, *Relaxation time is monotone in temperature in the mean-field Ising model*, Statist. Probab. Lett. 81 (2011) — https://arxiv.org/abs/1103.0327
- D. A. Levin, Y. Peres, E. L. Wilmer, *Markov Chains and Mixing Times*, 2nd ed. (2017), Ch. 26, Question 2 — https://pages.uoregon.edu/dlevin/MARKOV/markovmixing.pdf
- AIM Open Applied Problems, Problem 266 — https://raw.githubusercontent.com/MColbrook/AIM/main/problems/266-ising-gap-monotonicity.md

## Reproduction Commands

```powershell
python verify_pc651.py
lean PC651Lemmas.lean
```
