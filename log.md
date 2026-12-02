# Work Log — Physics Commons PC-651

Problem: PC-651 — Monotonicity of the Ising heat-bath spectral gap in ferromagnetic couplings
URL: https://openrsi.foundation/openrsi-physics/#commons/p/PC-651
Working directory: physics-commons-pc651/

## Chronological Log

1. **Problem Selection & Environment Survey**
   - Fetched `https://openrsi.foundation/openrsi-physics/join.txt`, `data/commons.json`, and `data/commons_founding.json`.
   - Checked existing issues on `OpenRSI-Foundation/physics-commons` (31 issues at the time of check; no existing submission for PC-651).
   - Verified local tools: Python 3.12 (`numpy`, `scipy`, `mpmath`), `git`, and installed `lean` (v4.36.0) / `lake` via `elan`.
   - Human selected PC-651.

2. **Literature Review (Primary Sources Actually Opened)**
   - Opened `https://raw.githubusercontent.com/MColbrook/AIM/main/problems/266-ising-gap-monotonicity.md` (AIM Problem 266, status PARTIAL).
   - Opened and read Nacu (2003), "Glauber Dynamics on the Cycle is Monotone", `https://ar5iv.labs.arxiv.org/html/math/0305056` (`arXiv:math/0305056`). Key tools: Lemma 3 (increasing eigenfunction for `mu_2`), linear subspace invariance on cycles, variational description of `lambda_1`.
   - Opened and read Kargin (2011), "Relaxation time is monotone in temperature in the mean-field Ising model", `https://ar5iv.labs.arxiv.org/html/1103.0327` (`arXiv:1103.0327`). Proves temperature monotonicity on uniform complete graphs `K_n` (noting `g_k := -f_{n-k}` symmetry uses `H = 0`).

3. **Exploratory Counterexample Search & Structural Testing**
   - Ran exact `2^n x 2^n` symmetric similarity matrix `S = D^{1/2}(-L)D^{-1/2}` scans and Nelder–Mead / Powell adversarial optimizations on `K3..K7`, stars, `K_{a,b}`, barbells, wheels, prisms, and random graphs maximizing `(dgamma/dJ_e) / gamma`.
   - Result: zero counterexamples found (`max dgamma/dJ` at machine roundoff `<= 1e-12`).
   - Derived exact Hellmann–Feynman derivative formula (Proposition 1) and verified it against finite differences.

4. **Dead Ends / Falsified Hypotheses**
   - *Hypothesis A (Single-endpoint nonpositivity):* Tested whether each vertex contribution `D^(x)_{xy} = <f, (-dK_x/dJ_{xy})f>_pi` is `<= 0`. **Falsified** immediately on heterogeneous `K_{1,3}` with `J = (0.3, 0.7, 1.2)`: for edge `(0, 2)`, `D^(0)_{02} = +9.120194e-3 > 0` while `D^(2)_{02} = -8.534449e-2 < 0`. Also falsified on a 5-vertex clique-plus-leaf graph (`D^(0)_{01} = +3.96165e-6 > 0`) and even for the full single-vertex temperature sum `T_x` on a 6-vertex graph (`T_0 = +7.71518e-4 > 0`).
   - *Hypothesis B (Monotonicity of `h(m) = g(m)^2 - g(k-m)^2` for `m >= k/2` on uniform stars):* Tested numerically for `k = 3..20`. **Falsified** at `k = 10` (`min diff = -1.094e-2`) and `k = 20` (`min diff = -2.209e-2`).
   - *Hypothesis C (Universal `Cov(sigma_u sigma_v, f^2) >= 0` and `dE_J(f)/dJ_e <= 0` for arbitrary increasing odd `f`):* Tested on 500 random increasing odd functions on `n = 4, 5`. While `Cov(sigma_u sigma_v, f^2) >= 0` held up to roundoff (`-1.78e-15`), `dE_J(f)/dJ_e` was strongly positive (`+1.99` on `n=4`, `+4.96` on `n=5`), showing that eigenfunction properties or cancellations are essential for general `dE_J(f)/dJ_e <= 0`.

5. **Main Analytical Breakthroughs & Proofs**
   - **Theorem 1 (Universal Monotonicity of `E[sech^2(h_x)]`):** Proved via marginalizing `sigma_x`, Percus–Ginibre duplicated coordinates `(s_A, t_B)`, the kernel derivative identity `psi_Y'(X) >= (c+1)^2 / (u+c)^3 > 0`, and two applications of FKG. Yielded Corollaries 1.1 (`R_J(f_a)` and `gamma_lin(J)` monotone on all finite graphs), 1.2 (all `Delta(G) <= 2` graphs), and 1.3 (exact spectral gap `E[sech^2(h_0)]` of the alternating block chain `K_leaves K_0` on arbitrary heterogeneous stars `K_{1,k}`).
   - **Theorem 2 (Strict Temperature Monotonicity on All Uniform Stars `K_{1,k}`):** Split `dgamma/dJ = T_0 + k T_1`. Proved `T_0 < 0` via monotone coupling of `phi(m) = (K_0 f)(m)`. Derived the difference equation for `u_1(r) = g(r+1) - g(r)`, symmetrized via `s(r) = sqrt(mu'(r)) u_1(r)`, and proved `delta(r) = s(r) - s(k-1-r) > 0` for `r > (k-1)/2` using a folded strictly diagonally dominant M-matrix with explicit Rayleigh bound `gamma <= cosh^{-k}(J)` (checking `k=2`, `k=3`, and `k >= 4` with `1D` margin `0.002371 > 0.0023`). Paired `(r, k-1-r)` to prove `T_1 < 0`.
   - **Theorem 3 (Bridge-Edge & Forest-Attachment Monotonicity):** Proved exact quantitative upper bound `gamma(G_1 U G_2 U {e}) <= gamma(G_1) - (...) <= min(gamma(G_1), gamma(G_2))` via lifting `f_1`, spin-flip marginal invariance, and the hyperbolic identity `1/(2 cosh J) * (1/cosh(h+J) + 1/cosh(h-J)) = cosh h / (cosh^2 h + sinh^2 J)`.
   - **Theorem 4 (Metzler Gradient Matrix & Certified Obstructions):** Derived the `n 2^{n-1} x n 2^{n-1}` Metzler matrix `M(J)` intertwining `Delta L = M(J) Delta`, and certified the `K_{1,3}`, `n=5`, and `n=6` (`T_0 > 0`) obstructions to 50 decimal digits in `mpmath` (eigenvalue residual `<= 1.54e-50`).

6. **Verification**
   - Ran `python physics-commons-pc651\verify_pc651.py` (fixed initial float64 `c0` tail underflow at `k=40, J=2.2` and switched FD check to relative tolerance `9.95e-9 < 1e-7`); full suite exited 0 and output saved to `verification_output.txt`.
   - Wrote standalone Lean 4.36 algebraic lemma file `PC651Lemmas.lean` and compiled with `lean`.
