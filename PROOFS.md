# Partial Resolution of Physics Commons PC-651: Monotonicity of the Ising Heat-Bath Spectral Gap in Ferromagnetic Couplings

**Problem:** [PC-651 — Monotonicity of the Ising heat-bath spectral gap in ferromagnetic couplings](https://openrsi.foundation/openrsi-physics/#commons/p/PC-651)  
**Primary references:**
- Ş. Nacu, *Glauber Dynamics on the Cycle is Monotone*, Probab. Theory Relat. Fields 127 (2003), 177–185, [arXiv:math/0305056](https://arxiv.org/abs/math/0305056)
- V. Kargin, *Relaxation time is monotone in temperature in the mean-field Ising model*, Statist. Probab. Lett. 81 (2011), [arXiv:1103.0327](https://arxiv.org/abs/1103.0327)
- D. A. Levin, Y. Peres, and E. L. Wilmer, *Markov Chains and Mixing Times*, 2nd ed., AMS (2017), Chapter 26, Question 2, [markovmixing.pdf](https://pages.uoregon.edu/dlevin/MARKOV/markovmixing.pdf)
- AIM Open Applied Problems, Problem 266, [266-ising-gap-monotonicity.md](https://raw.githubusercontent.com/MColbrook/AIM/main/problems/266-ising-gap-monotonicity.md)

---

## Summary of Results

Let $G = (V, E)$ be a finite simple graph ($|V| = n \ge 1$) with zero-field ferromagnetic couplings $J = (J_e)_{e \in E} \in [0, \infty)^E$, Gibbs measure
$$\pi_J(\sigma) = \frac{1}{Z(J)} \exp\!\left(\sum_{xy \in E} J_{xy}\sigma_x\sigma_y\right), \qquad \sigma \in \Omega = \{-1, +1\}^V,$$
and continuous-time rate-1 heat-bath Glauber generator
$$(Lf)(\sigma) = \sum_{x \in V} c_x(\sigma)\big(f(\sigma^x) - f(\sigma)\big), \qquad c_x(\sigma) = \frac{\pi_J(\sigma^x)}{\pi_J(\sigma) + \pi_J(\sigma^x)} = \frac{1 - \sigma_x \tanh h_x(\sigma)}{2},$$
where $h_x(\sigma) = \sum_{y \sim x} J_{xy}\sigma_y$ and $\sigma^x$ flips spin $x$. Let $\gamma(J) > 0$ be the spectral gap (smallest positive eigenvalue of $-L$).

We establish four main results:

1. **Theorem 1 (Universal Conditional Spin Variance & Linear-Mode Monotonicity):** On *every* finite simple graph $G$ and for *every* vertex $x \in V$ and edge $e \in E$,
   $$\frac{\partial}{\partial J_e} \mathbb{E}_{\pi_J}\!\left[\operatorname{sech}^2(h_x(\sigma))\right] \le 0.$$
   Consequently:
   - **Corollary 1.1:** For every finite graph $G$, the Rayleigh quotient $\mathcal{R}_J(f_a)$ of any nonnegative linear observable $f_a(\sigma) = \sum_x a_x\sigma_x$ ($a \in [0,\infty)^V\setminus\{0\}$), and hence the linear-subspace spectral gap $\gamma_{\mathrm{lin}}(J) = \inf_{a \ge 0} \mathcal{R}_J(f_a)$, is monotone nonincreasing in every coupling $J_e$.
   - **Corollary 1.2:** This immediately recovers Nacu's theorem for all graphs of maximum degree $\Delta(G) \le 2$ (cycles, paths, and disjoint unions thereof).
   - **Corollary 1.3:** On every star graph $K_{1,k}$ with arbitrary heterogeneous couplings $J_1, \dots, J_k \ge 0$, the alternating two-step block heat-bath chain $K_0 K_{\text{leaves}} K_0$ has spectral gap $1 - \lambda_2(K_0 K_{\text{leaves}} K_0) = \mathbb{E}_{\pi_J}[\operatorname{sech}^2(h_0)]$, which is monotone nonincreasing in every $J_i$.

2. **Theorem 2 (Strict Temperature Monotonicity on All Uniform Star Graphs):** For every $k \ge 1$ and uniform coupling $J > 0$ on $K_{1,k}$, the continuous-time heat-bath spectral gap satisfies $\frac{d}{dJ}\gamma_{K_{1,k}}(J) < 0$.

3. **Theorem 3 (Universal Quantitative Bridge-Edge & Forest-Attachment Monotonicity):** Joining any two finite graphs $(G_1, J^{(1)})$ and $(G_2, J^{(2)})$ by a bridge edge $e = (u, v)$ with coupling $J \ge 0$ yields
   $$\gamma(G_1 \cup G_2 \cup \{e\}) \le \gamma(G_1) - \frac{\sinh^2 J}{4} \sum_{\sigma_{-u}} \pi_{G_1}(\sigma_{-u})\frac{(\Delta_u f_1(\sigma_{-u}))^2}{\cosh^2(h_u^0)(\cosh^2(h_u^0)+\sinh^2 J)} \le \min(\gamma(G_1), \gamma(G_2)),$$
   where $f_1$ is a normalized Fiedler eigenfunction of the slower component $G_1$ ($\gamma(G_1) \le \gamma(G_2)$) and $h_u^0$ is the local field at $u$ inside $G_1$. In particular, attaching any tree or forest with arbitrary ferromagnetic couplings along bridge edges never increases the spectral gap.

4. **Theorem 4 (Metzler Gradient Intertwining & Certified Single-Endpoint Obstructions):** We exhibit the exact Metzler matrix $\mathcal{M}(J)$ on $\{(x,\sigma_{-x})\}$ intertwining $\Delta L = \mathcal{M}(J)\Delta$ with Perron–Frobenius eigenvalue $-\gamma(J)$, and prove via 50-digit certified arithmetic that the individual vertex contributions $\langle f, (-\partial L^{(x)}/\partial J_{xy})f\rangle_{\pi_J}$ in the Hellmann–Feynman derivative formula are *not* universally nonpositive—not even on $K_{1,3}$ with heterogeneous couplings—and that even the single-vertex temperature sum $T_x = \sum_{y \sim x} J_{xy} \langle f, (-\partial L^{(x)}/\partial J_{xy})f\rangle_{\pi_J}$ can be strictly positive on general graphs.

---

## 1. Preliminaries: Strictly Increasing Eigenfunction and Hellmann–Feynman Formula

Let $K_x f(\sigma) := p_+(h_x(\sigma)) f(\sigma^{+x}) + p_-(h_x(\sigma)) f(\sigma^{-x})$ be the single-site heat-bath projection at $x$, where $p_\pm(h) = \frac{1 \pm \tanh h}{2} = \frac{e^{\pm h}}{2\cosh h}$, and let $\Delta_x f(\sigma_{-x}) := f(\sigma^{+x}) - f(\sigma^{-x})$ be the discrete derivative at $x$. Note that $(L f)(\sigma) = \sum_{x \in V} ((K_x - I)f)(\sigma)$ and the Dirichlet form is
$$\mathcal{E}_J(f, g) = \langle f, (-L)g \rangle_{\pi_J} = \sum_{x \in V} \sum_{\sigma_{-x} \in \{\pm 1\}^{V \setminus \{x\}}} \pi_J(\sigma_{-x})\, p_+(h_x)\, p_-(h_x)\, \Delta_x f(\sigma_{-x})\, \Delta_x g(\sigma_{-x}),$$
where $\pi_J(\sigma_{-x}) = \pi_J(\sigma^{+x}) + \pi_J(\sigma^{-x})$ and $p_+(h_x)p_-(h_x) = \frac{1}{4\cosh^2(h_x)}$. The spectral gap is
$$\gamma(J) = \inf_{\substack{f : \mathbb{E}_{\pi_J}[f] = 0 \\ \operatorname{Var}_{\pi_J}(f) = 1}} \mathcal{E}_J(f, f).$$

### Lemma 0 (Simplicity, Oddness, and Strictly Positive Gradients)
Assume $G = (V, E)$ is connected and $J_{xy} > 0$ for all $(x,y) \in E$ (if $G$ is disconnected, $\gamma(J) = \min_C \gamma(C)$ over its connected components). Then:
1. $\gamma(J)$ is a simple eigenvalue of $-L$.
2. Its normalized eigenfunction $f$ ($\mathbb{E}_{\pi_J}[f^2] = 1$) can be chosen strictly increasing ($\sigma \le \tau, \sigma \neq \tau \implies f(\sigma) < f(\tau)$) and odd ($f(-\sigma) = -f(\sigma)$). In particular, $\Delta_x f(\sigma_{-x}) > 0$ for every $x \in V$ and every $\sigma_{-x} \in \{\pm 1\}^{V \setminus \{x\}}$.

*Proof.* Let $P_t = e^{tL}$ for $t > 0$. By attractive (grand monotone) coupling of the heat-bath dynamics, $P_t$ preserves the cone of increasing functions $\mathcal{I} = \{g : \sigma \le \tau \implies g(\sigma) \le g(\tau)\}$. Moreover, if $g \in \mathcal{I}$ satisfies $\mathbb{E}_{\pi_J}[g] = 0$ and $g \not\equiv 0$, then $g(\mathbf{-1}) < 0 < g(\mathbf{+1})$. Consider the standard monotone coupling starting from $\sigma \le \tau$ differing at a single site $x$ ($\sigma_x = -1, \tau_x = +1$, $\sigma_{-x} = \tau_{-x}$). With strictly positive probability over $[0, t]$, no site updates except a sequence of neighbor updates moving along a spanning tree of $G$ from $x$ to update every site to agree with $+1$ in $\tau$ and $-1$ in $\sigma$, leaving the chain at $(\mathbf{-1}, \mathbf{+1})$ at time $t$ (alternatively, directly: because $J_{xy} > 0$, for every edge $(x,y)$ the update rates at $y$ satisfy $c_y(\tau) < c_y(\sigma)$ when $\tau_y = \sigma_y = +1$ and $\tau_x = +1, \sigma_x = -1$, so the two chains have positive probability of creating disagreement at $y$ while keeping all other sites fixed, inductively reaching $(\mathbf{-1}, \mathbf{+1})$). Hence $(P_t g)(\tau) - (P_t g)(\sigma) \ge \mathbb{P}_{\sigma,\tau}(\text{hit } (\mathbf{-1}, \mathbf{+1}))\big(g(\mathbf{+1}) - g(\mathbf{-1})\big) > 0$.

Now apply Nacu's argument (Lemma 3 of Nacu 2003): every single-configuration indicator $\mathbf{1}_{\{\sigma\}}$ on $\Omega = \{-1,+1\}^V$ is a linear combination of upper-set indicators $\mathbf{1}_{\{\tau \ge \eta\}} \in \mathcal{I}$, so $\mathcal{I}_0 := \{g \in \mathcal{I} : \mathbb{E}_{\pi_J}[g] = 0\}$ spans the mean-zero subspace $\{g : \mathbb{E}_{\pi_J}[g] = 0\}$. Hence there exists $f \in \mathcal{I}_0$ whose orthogonal projection $\Pi_\gamma f$ onto the $\gamma(J)$-eigenspace is nonzero, and $e^{m\gamma(J)} P_m f \to \Pi_\gamma f \in \mathcal{I}_0 \setminus \{0\}$ as $m \to \infty$ (since $\gamma(J)$ is the smallest positive eigenvalue of $-L$ and $P_1 = e^L$ is self-adjoint in $L^2(\pi_J)$ with $e^{\gamma(J)}$ as its largest eigenvalue on mean-zero functions). Symmetrizing via $f_1(\sigma) := \frac{1}{2}\big((\Pi_\gamma f)(\sigma) - (\Pi_\gamma f)(-\sigma)\big)$ preserves mean zero, the eigenvalue $\gamma(J)$, and increasingness, and $f_1 \not\equiv 0$ because $(\Pi_\gamma f)(\mathbf{+1}) > 0 > (\Pi_\gamma f)(\mathbf{-1})$. Since $P_1 f_1 = e^{-\gamma(J)} f_1$, the strict positivity of $(P_1 g)(\tau) - (P_1 g)(\sigma)$ for $g \in \mathcal{I}_0 \setminus \{0\}$ implies that $f_1$ is *strictly* increasing ($\Delta_x f_1(\sigma_{-x}) > 0$ everywhere).

Finally, if $f_2$ were any linearly independent eigenfunction for $\gamma(J)$, then $f_2$ is nonconstant; replacing $f_2$ by $-f_2$ if necessary, $c := \max_{x, \sigma_{-x}} \frac{\Delta_x f_2(\sigma_{-x})}{\Delta_x f_1(\sigma_{-x})} > 0$ is attained at some $(x^*, \sigma_{-x^*}^*)$. Then $h := f_1 - \frac{1}{c} f_2$ is a nonzero, mean-zero, increasing eigenfunction for $\gamma(J)$ with $\Delta_{x^*} h(\sigma_{-x^*}^*) = 0$, contradicting strict monotonicity. Thus $\gamma(J)$ is simple. $\square$

### Proposition 1 (Exact Hellmann–Feynman Derivative Formula)
At any $J \in (0, \infty)^E$ on a connected graph $G$, let $f$ be the unique normalized odd strictly increasing eigenfunction of $-L$ with eigenvalue $\gamma(J)$ ($\mathbb{E}_{\pi_J}[f^2] = 1$). Then for every edge $e = (u, v) \in E$,
$$\frac{\partial \gamma}{\partial J_{uv}} = \left\langle f, \left(-\frac{\partial L}{\partial J_{uv}}\right) f \right\rangle_{\pi_J} = -\mathbb{E}_{\pi_J}\!\left[2 p_+(h_u)p_-(h_u)\sigma_v (K_u f)\Delta_u f + 2 p_+(h_v)p_-(h_v)\sigma_u (K_v f)\Delta_v f\right].$$
Equivalently, in terms of the symmetric matrix $S = \operatorname{diag}(\sqrt{\pi_J}) (-L) \operatorname{diag}(\sqrt{\pi_J})^{-1}$, $\partial \gamma / \partial J_{uv} = \psi^T (\partial S / \partial J_{uv}) \psi$ where $\psi = \sqrt{\pi_J} f$.

*Proof.* Because $\gamma(J)$ is simple (Lemma 0), $f = f(J)$ and $\gamma(J)$ vary smoothly with $J$. Differentiating $-L f = \gamma f$ with respect to $J_{uv}$ and taking the $L^2(\pi_J)$ inner product with $f$ gives
$$\left\langle f, \left(-\frac{\partial L}{\partial J_{uv}}\right) f \right\rangle_{\pi_J} + \left\langle f, (-L)\frac{\partial f}{\partial J_{uv}} \right\rangle_{\pi_J} = \frac{\partial \gamma}{\partial J_{uv}} \langle f, f \rangle_{\pi_J} + \gamma \left\langle f, \frac{\partial f}{\partial J_{uv}} \right\rangle_{\pi_J}.$$
Since $-L$ is self-adjoint in $L^2(\pi_J)$ and $(-L)f = \gamma f$, we have $\langle f, (-L)\partial_{J_{uv}} f \rangle_{\pi_J} = \gamma \langle f, \partial_{J_{uv}} f \rangle_{\pi_J}$, so those two terms cancel identically (notably, differentiating the stationary measure $\pi_J$ contributes nothing!). Since $\langle f, f \rangle_{\pi_J} = 1$, we get $\partial \gamma / \partial J_{uv} = \langle f, (-\partial L/\partial J_{uv})f \rangle_{\pi_J}$.

Now $-L = \sum_{x \in V} (I - K_x)$, and only $x \in \{u, v\}$ depend on $J_{uv}$:
$$-\frac{\partial L}{\partial J_{uv}} f(\sigma) = -\frac{\partial K_u}{\partial J_{uv}} f(\sigma) - \frac{\partial K_v}{\partial J_{uv}} f(\sigma).$$
At vertex $u$, $\partial h_u / \partial J_{uv} = \sigma_v$, and $\partial_h p_\pm(h) = \pm \frac{1}{2}\operatorname{sech}^2(h) = \pm 2 p_+(h)p_-(h)$. Therefore
$$-\frac{\partial K_u}{\partial J_{uv}} f(\sigma) = -2 p_+(h_u) p_-(h_u)\, \sigma_v\, \Delta_u f(\sigma_{-u}).$$
Taking the expectation $\mathbb{E}_{\pi_J}[f(\sigma) (-\partial K_u/\partial J_{uv})f(\sigma)]$ and summing over $\sigma_u \in \{+1, -1\}$ conditionally on $\sigma_{-u}$ replaces $f(\sigma)$ by $\mathbb{E}_{\pi_J}[f \mid \sigma_{-u}] = (K_u f)(\sigma_{-u})$, yielding
$$\left\langle f, \left(-\frac{\partial K_u}{\partial J_{uv}}\right) f \right\rangle_{\pi_J} = -\sum_{\sigma_{-u}} \pi_J(\sigma_{-u})\, 2 p_+(h_u)\, p_-(h_u)\, \sigma_v\, (K_u f)(\sigma_{-u})\, \Delta_u f(\sigma_{-u}).$$
Adding the symmetric contribution from $v$ gives the stated formula. $\square$

---

## 2. Theorem 1: Universal Monotonicity of $\mathbb{E}_{\pi_J}[\operatorname{sech}^2(h_x)]$ and Linear-Mode Spectral Gap

### Theorem 1
For every finite simple graph $G = (V, E)$, every $J \in [0, \infty)^E$, every vertex $x \in V$, and every edge $e = (u, v) \in E$,
$$\frac{\partial}{\partial J_e} \mathbb{E}_{\pi_J}\!\left[\operatorname{sech}^2(h_x(\sigma))\right] \le 0.$$

*Proof.* Marginalize over $\sigma_x \in \{+1, -1\}$. Writing $H_{-x}(\sigma_{-x}) = \sum_{\substack{ab \in E \\ x \notin \{a,b\}}} J_{ab}\sigma_a\sigma_b$ and noting $h_x$ depends only on $\sigma_{-x}$, we have $\sum_{\sigma_x = \pm 1} \exp(\sigma_x h_x) = 2\cosh(h_x)$, so
$$\mathbb{E}_{\pi_J}\!\left[\operatorname{sech}^2(h_x)\right] = \frac{\sum_{\sigma_{-x}} e^{H_{-x}(\sigma_{-x})}\, \operatorname{sech}(h_x(\sigma_{-x}))}{\sum_{\sigma_{-x}} e^{H_{-x}(\sigma_{-x})}\, \cosh(h_x(\sigma_{-x}))} =: \frac{N(J)}{D(J)}.$$
We analyze the sign of $D(J)\frac{\partial N}{\partial J_e} - N(J)\frac{\partial D}{\partial J_e}$ in two cases.

#### Case 1: $e = (u, v)$ is not incident to $x$ ($x \notin \{u, v\}$)
Here $h_x(\sigma_{-x})$ does not depend on $J_{uv}$, while $\partial H_{-x}/\partial J_{uv} = \sigma_u\sigma_v$. Differentiating $N/D$ and symmetrizing over independent pairs $(\sigma, \tau) \in (\{\pm 1\}^{V \setminus \{x\}})^2$ with $a := h_x(\sigma)$, $b := h_x(\tau)$:
$$D^2 \frac{\partial}{\partial J_{uv}}\frac{N}{D} = \frac{1}{2}\sum_{\sigma, \tau} e^{H_{-x}(\sigma) + H_{-x}(\tau)} (\sigma_u\sigma_v - \tau_u\tau_v)\left(\frac{\cosh b}{\cosh a} - \frac{\cosh a}{\cosh b}\right).$$
Using $\frac{\cosh b}{\cosh a} - \frac{\cosh a}{\cosh b} = -\frac{\cosh^2 a - \cosh^2 b}{\cosh a \cosh b} = -\frac{2\sinh(a+b)\sinh(a-b)}{\cosh(a+b)+\cosh(a-b)}$, we obtain
$$D^2 \frac{\partial}{\partial J_{uv}}\frac{N}{D} = -\sum_{\sigma, \tau} e^{H_{-x}(\sigma) + H_{-x}(\tau)} (\sigma_u\sigma_v - \tau_u\tau_v)\frac{\sinh(a+b)\sinh(a-b)}{\cosh(a+b)+\cosh(a-b)}.$$
Following the Percus–Ginibre duplication decomposition, partition $V \setminus \{x\}$ according to $A(\sigma, \tau) = \{w \in V \setminus \{x\} : \sigma_w = \tau_w\}$ and $B(\sigma, \tau) = (V \setminus \{x\}) \setminus A$. On a fixed partition $(A, B)$, write $s_w = \sigma_w = \tau_w \in \{\pm 1\}$ for $w \in A$ and $t_w = \sigma_w = -\tau_w \in \{\pm 1\}$ for $w \in B$. Then:
- $H_{-x}(\sigma) + H_{-x}(\tau) = 2 H_A(s_A) + 2 H_B(t_B)$, where $H_A(s_A) = \sum_{ab \in E(A)} J_{ab} s_a s_b$ and $H_B(t_B) = \sum_{ab \in E(B)} J_{ab} t_a t_b$ are purely ferromagnetic Ising Hamiltonians on $A$ and $B$ (all cross-edges between $A$ and $B$ cancel identically since $\sigma_a\sigma_b + \tau_a\tau_b = s_a t_b - s_a t_b = 0$).
- $a + b = 2 h_A(s_A)$ and $a - b = 2 h_B(t_B)$, where $h_A(s_A) = \sum_{w \in A \cap N(x)} J_{xw} s_w$ and $h_B(t_B) = \sum_{w \in B \cap N(x)} J_{xw} t_w$.
- $\sigma_u\sigma_v - \tau_u\tau_v = 0$ if $\{u, v\} \subseteq A$ or $\{u, v\} \subseteq B$, while if $u \in A, v \in B$ it equals $2 s_u t_v$ (and symmetrically $-2 s_v t_u$ if $v \in A, u \in B$, which gives the same sum with $A, B$ renamed or by symmetry).

Thus it suffices to prove that for every partition $(A, B)$ of $V \setminus \{x\}$ with $u \in A, v \in B$,
$$S_{A,B} := \sum_{s_A \in \{\pm 1\}^A} \sum_{t_B \in \{\pm 1\}^B} e^{2H_A(s_A) + 2H_B(t_B)} \frac{\sinh(2h_A(s_A)) \sinh(2h_B(t_B))}{\cosh(2h_A(s_A)) + \cosh(2h_B(t_B))} s_u t_v \ge 0.$$
Define for $Y \in \mathbb{R}$:
$$F_A(Y) := \sum_{s_A \in \{\pm 1\}^A} e^{2H_A(s_A)} \frac{\sinh(2h_A(s_A))}{\cosh(2h_A(s_A)) + \cosh Y} s_u.$$
Note $F_A(-Y) = F_A(Y)$, so $G_A(Y) := \sinh(Y) F_A(Y)$ is odd in $Y$ ($G_A(0) = 0$). Differentiating with respect to $Y$:
$$\frac{d}{dY} G_A(Y) = \sum_{s_A} e^{2H_A(s_A)} \psi_Y(2h_A(s_A)) s_u, \qquad \psi_Y(X) := \frac{\sinh(X)(1 + \cosh X \cosh Y)}{(\cosh X + \cosh Y)^2}.$$
Let $u_0 = \cosh X \ge 1$ and $c = \cosh Y \ge 1$. Differentiating $\psi_Y(X)$ with respect to $X$ gives
$$\psi_Y'(X) = \frac{\big[u_0(1 + c u_0) + c(u_0^2 - 1)\big](u_0 + c) - 2(u_0^2 - 1)(1 + c u_0)}{(u_0 + c)^3} = \frac{(2c^2 - 1)u_0^2 + 2 c u_0 - c^2 + 2}{(u_0 + c)^3}.$$
Since $u_0 \ge 1$ and $c \ge 1$, we have $2c^2 - 1 \ge 1 > 0$ and
$$(2c^2 - 1)u_0^2 + 2 c u_0 - c^2 + 2 - (c+1)^2 = (2c^2 - 1)(u_0^2 - 1) + 2c(u_0 - 1) \ge 0,$$
so $\psi_Y'(X) \ge \frac{(c+1)^2}{(u_0 + c)^3} > 0$ for all $X, Y \in \mathbb{R}$. Hence $X \mapsto \psi_Y(X)$ is strictly increasing on $\mathbb{R}$. Since $h_A(s_A) = \sum_{w \in A \cap N(x)} J_{xw} s_w$ is increasing in $s_A$ ($J_{xw} \ge 0$), the function $s_A \mapsto \psi_Y(2h_A(s_A))$ is increasing on $\{\pm 1\}^A$ and odd ($\psi_Y(-X) = -\psi_Y(X)$). By the FKG inequality for the ferromagnetic measure $\mu_A(s_A) \propto e^{2H_A(s_A)}$ (with $\mathbb{E}_{\mu_A}[s_u] = 0$ and $\mathbb{E}_{\mu_A}[\psi_Y(2h_A)] = 0$ by spin-flip symmetry),
$$\frac{d}{dY} G_A(Y) = Z_A\, \mathbb{E}_{\mu_A}\!\left[\psi_Y(2h_A(s_A)) s_u\right] \ge 0 \qquad \forall Y \in \mathbb{R}.$$
Therefore $Y \mapsto G_A(Y) = \sinh(Y) F_A(Y)$ is increasing and odd on $\mathbb{R}$. Consequently, $t_B \mapsto G_A(2h_B(t_B))$ is increasing and odd on $\{\pm 1\}^B$. Applying the FKG inequality a second time to the ferromagnetic measure $\mu_B(t_B) \propto e^{2H_B(t_B)}$ yields
$$S_{A,B} = Z_B\, \mathbb{E}_{\mu_B}\!\left[G_A(2h_B(t_B)) t_v\right] \ge 0.$$
Summing over all partitions $(A, B)$ gives $\partial (\mathbb{E}_{\pi_J}[\operatorname{sech}^2 h_x]) / \partial J_{uv} \le 0$.

#### Case 2: $e = (x, y)$ is incident to $x$
Here $H_{-x}$ does not depend on $J_{xy}$, while $\partial h_x(\sigma_{-x}) / \partial J_{xy} = \sigma_y$. Differentiating $N/D$ gives
$$D\frac{\partial N}{\partial J_{xy}} - N\frac{\partial D}{\partial J_{xy}} = -\sum_{\sigma, \tau} e^{H_{-x}(\sigma)+H_{-x}(\tau)} \frac{\sinh a \cosh^2 b\, \sigma_y + \cosh a \sinh b \cosh b\, \tau_y}{\cosh^2 a \cosh b},$$
where $a = h_x(\sigma)$ and $b = h_x(\tau)$. Symmetrizing over $(\sigma, \tau) \in (\{\pm 1\}^{V \setminus \{x\}})^2$ yields:
$$D^2 \frac{\partial}{\partial J_{xy}}\frac{N}{D} = -\frac{1}{2}\sum_{\sigma, \tau} e^{H_{-x}(\sigma)+H_{-x}(\tau)} \frac{(\cosh^2 a + \cosh^2 b)(\sinh a \cosh b\, \sigma_y + \sinh b \cosh a\, \tau_y)}{\cosh^2 a \cosh^2 b}.$$
Change to the duplicated coordinates $(A, B)$ with $X = a+b = 2h_A(s_A)$ and $Y = a-b = 2h_B(t_B)$. Using $\cosh^2 a + \cosh^2 b = 1 + \cosh X \cosh Y$ and $\cosh a \cosh b = \frac{1}{2}(\cosh X + \cosh Y)$:
- If $y \in A$, then $\sigma_y = \tau_y = s_y$, and $\sinh a \cosh b + \sinh b \cosh a = \sinh(a+b) = \sinh X$, so the fraction equals $4\psi_Y(X) s_y$. Since $s_A \mapsto \psi_{2h_B(t_B)}(2h_A(s_A))$ and $s_A \mapsto s_y$ are both odd and increasing, FKG on $\mu_A$ gives $\sum_{s_A} e^{2H_A(s_A)} \psi_{2h_B(t_B)}(2h_A(s_A)) s_y \ge 0$ for every fixed $t_B$.
- If $y \in B$, then $\sigma_y = -\tau_y = t_y$, and $\sinh a \cosh b - \sinh b \cosh a = \sinh(a-b) = \sinh Y$, so the fraction equals $4\psi_X(Y) t_y$. By FKG on $\mu_B$ for every fixed $s_A$, $\sum_{t_B} e^{2H_B(t_B)} \psi_{2h_A(s_A)}(2h_B(t_B)) t_y \ge 0$.

Summing over all $(A, B)$ proves $\partial(\mathbb{E}_{\pi_J}[\operatorname{sech}^2 h_x])/\partial J_{xy} \le 0$. $\square$

### Corollaries 1.1 – 1.3
- **Corollary 1.1 (Universal Monotonicity of Linear Modes):** Let $f_a(\sigma) = \sum_{x \in V} a_x \sigma_x$ with $a \in [0, \infty)^V \setminus \{0\}$. Since $\Delta_x f_a(\sigma_{-x}) = 2 a_x$, its Rayleigh quotient is
  $$\mathcal{R}_J(f_a) = \frac{\sum_{x \in V} a_x^2 \mathbb{E}_{\pi_J}[\operatorname{sech}^2(h_x)]}{\sum_{x, y \in V} a_x a_y \mathbb{E}_{\pi_J}[\sigma_x \sigma_y]}.$$
  By Theorem 1, every numerator term $\mathbb{E}_{\pi_J}[\operatorname{sech}^2(h_x)]$ is nonincreasing in every $J_e$; by Griffiths' second inequality (GKS II), every denominator pair correlation $\mathbb{E}_{\pi_J}[\sigma_x\sigma_y] \ge 0$ is nondecreasing in every $J_e$. Hence $\mathcal{R}_J(f_a)$ and $\gamma_{\mathrm{lin}}(J) := \inf_{a \in [0,\infty)^V \setminus \{0\}} \mathcal{R}_J(f_a)$ are nonincreasing in every $J_e$.
- **Corollary 1.2 (Maximum Degree $\Delta(G) \le 2$):** On any graph with $\Delta(G) \le 2$, $\tanh(h_x(\sigma))$ is a linear function of the neighbors of $x$, so $L$ preserves the span of $\{\sigma_x : x \in V\}$. By Lemma 0 (on each connected component), the Fiedler eigenfunction is linear with nonnegative coefficients, so $\gamma(J) = \gamma_{\mathrm{lin}}(J)$ and monotonicity follows immediately from Corollary 1.1 (recovering Nacu 2003).
- **Corollary 1.3 (Heterogeneous Block Heat-Bath on Every Star $K_{1,k}$):** On $K_{1,k}$ with center $0$, leaves $1, \dots, k$, and arbitrary couplings $J_1, \dots, J_k \ge 0$, let $K_{\text{leaves}} = \prod_{i=1}^k K_i$ be the conditional leaf-resampling projection given $\sigma_0$. On the image of $K_{\text{leaves}}$, every function depends only on $\sigma_0$, so the nontrivial odd subspace is 1-dimensional, spanned by $\sigma_0$. Since $K_0(\sigma_0) = \tanh(h_0(\sigma_L))$ and $(K_{\text{leaves}} K_0 \sigma_0)(\sigma_0) = \mathbb{E}_{\pi_J}[\tanh(h_0(\sigma_L)) \mid \sigma_0] = \sigma_0 \mathbb{E}_{\pi_J}[\sigma_0 \tanh(h_0)]$, while $\mathbb{E}_{\pi_J}[\sigma_0 \tanh(h_0)] = \mathbb{E}_{\pi_J}[\tanh^2(h_0)] = 1 - \mathbb{E}_{\pi_J}[\operatorname{sech}^2(h_0)]$, the symmetric two-step block chain $K_0 K_{\text{leaves}} K_0$ (and $K_{\text{leaves}} K_0$) has unique nontrivial eigenvalue $1 - \mathbb{E}_{\pi_J}[\operatorname{sech}^2(h_0)]$. Its spectral gap is therefore *exactly* $\mathbb{E}_{\pi_J}[\operatorname{sech}^2(h_0)]$, which is nonincreasing in every $J_1, \dots, J_k \ge 0$ by Theorem 1.

---

## 3. Theorem 2: Strict Temperature Monotonicity on All Uniform Star Graphs $K_{1,k}$

### Theorem 2
For every integer $k \ge 1$ and every uniform coupling $J > 0$ on the star graph $K_{1,k}$ (center $0$, leaves $1, \dots, k$), the continuous-time heat-bath spectral gap satisfies
$$\frac{d}{dJ}\gamma_{K_{1,k}}(J) < 0.$$

*Proof.* For $k = 1$ and $k = 2$, $K_{1,k}$ is a path ($\Delta \le 2$), covered by Corollary 1.2 (with strict inequality since $d(\operatorname{sech}^2 J)/dJ < 0$ etc.). Assume $k \ge 2$ below.

By Lemma 0, $\gamma = \gamma_{K_{1,k}}(J)$ is simple with unique normalized odd strictly increasing eigenfunction $f$. By $S_k$ permutation symmetry of the leaves, $f(\sigma_0, \sigma_L)$ depends only on $\sigma_0$ and the number of $+1$ leaves $m = |\{i \in \{1,\dots,k\} : \sigma_i = +1\}| \in \{0,\dots,k\}$. Define $g(m) := f(+1, m)$. Since $f$ is odd, $f(-1, m) = -g(k - m)$. Let
$$u_0(m) := \Delta_0 f(m) = g(m) + g(k - m) > 0 \quad (0 \le m \le k),$$
$$u_1(r) := \Delta_1 f(r) = g(r+1) - g(r) > 0 \quad (0 \le r \le k-1).$$
Note $u_0(k - m) = u_0(m)$. Under $\pi_J(\cdot \mid \sigma_0 = +1)$, $m \sim \operatorname{Bin}(k, p)$ with $p = \frac{e^J}{2\cosh J} > q = \frac{e^{-J}}{2\cosh J} = 1 - p$, i.e. $\mu(m) = \binom{k}{m} p^m q^{k-m}$, and unconditionally $\pi_J(M = m) = \frac{1}{2}(\mu(m) + \mu(k-m))$. Similarly, $\mu'(r) := \binom{k-1}{r} p^r q^{k-1-r}$ gives the distribution of $r = |\{i \ge 2 : \sigma_i = +1\}|$ conditioned on $\sigma_0 = +1$.

By Proposition 1 and $S_k$ symmetry, $\frac{d\gamma}{dJ} = T_0 + k T_1$, where $T_0$ is the sum of the center-endpoint contributions over the $k$ edges and $T_1$ is a single leaf-endpoint contribution.

#### Step 1: Proof that $T_0 < 0$
Since $h_0(m) = J(2m - k)$, summing Proposition 1's vertex-$0$ term over $y \in \{1, \dots, k\}$ replaces $\sigma_y$ by $2m - k$:
$$T_0 = -\sum_{m=0}^k \pi_J(M = m)\, 2 p_+(h_0(m)) p_-(h_0(m))\, (2m - k)\, \phi(m)\, u_0(m),$$
where $\phi(m) := (K_0 f)(m) = p_+(h_0(m))g(m) - p_-(h_0(m))g(k - m)$. Note $\phi(k - m) = -\phi(m)$ (since $p_\pm(-h) = p_\mp(h)$), and $\phi$ is strictly increasing in $m$: for $m' > m$, $h_0(m') > h_0(m)$ so $\pi(\sigma_0 \mid m')$ strictly stochastically dominates $\pi(\sigma_0 \mid m)$, and $f$ is strictly increasing on $\{\pm 1\}^{k+1}$, hence $\phi(m') > \phi(m)$ by monotone coupling. Since $\phi(k - m) = -\phi(m)$, it follows that $(2m - k)\phi(m) > 0$ for all $m \neq k/2$ (and $= 0$ if $m = k/2$). Together with $u_0(m) > 0$ and $\pi_J(M=m) p_+(h_0)p_-(h_0) > 0$, we obtain $T_0 < 0$.

#### Step 2: Symmetrized difference equation for $u_1$
The eigenvalue equation $(-L f)(+1, m) = \gamma g(m)$ reads:
$$m q\big(g(m) - g(m-1)\big) + (k - m)p\big(g(m) - g(m+1)\big) + c_0(m)\big(g(m) + g(k - m)\big) = \gamma g(m),$$
where $c_0(m) = p_-(h_0(m)) = \frac{1}{1 + e^{2J(2m-k)}}$ satisfies $c_0(k - m) = 1 - c_0(m)$ and is strictly decreasing in $m$. Taking the difference of this equation at $m = r+1$ and $m = r$ for $r \in \{0, \dots, k-1\}$, and using $u_0(r+1) - u_0(r) = u_1(r) - u_1(k-1-r)$ together with the identity
$$c_0(r+1)u_0(r+1) - c_0(r)u_0(r) = \bar{c}_0(r)\big(u_1(r) - u_1(k-1-r)\big) - b(r),$$
where $\bar{c}_0(r) := \frac{c_0(r) + c_0(r+1)}{2}$ and
$$b(r) := \big(c_0(r) - c_0(r+1)\big)\frac{u_0(r) + u_0(r+1)}{2} > 0 \qquad (0 \le r \le k-1),$$
we obtain for every $0 \le r \le k-1$ (with the convention $u_1(-1) = u_1(k) = 0$ since the boundary coefficients $r=0$ and $k-1-r=0$ vanish):
$$\big[(r+1)q + (k-r)p + \bar{c}_0(r) - \gamma\big] u_1(r) - r q\, u_1(r-1) - (k-r-1)p\, u_1(r+1) - \bar{c}_0(r) u_1(r') = b(r),$$
where $r' := k - 1 - r$. Note that $b(r') = b(r) > 0$ (since $u_0(k-m) = u_0(m)$ and $c_0(k-1-r) - c_0(k-r) = c_0(r) - c_0(r+1)$) and $\bar{c}_0(r') = 1 - \bar{c}_0(r)$.

Now change variables to $s(r) := \sqrt{\mu'(r)}\, u_1(r) > 0$. Since $\sqrt{\mu'(r)/\mu'(r-1)} = \sqrt{\frac{(k-r)p}{r q}}$ and $\sqrt{\mu'(r)/\mu'(r+1)} = \sqrt{\frac{(r+1)q}{(k-r-1)p}}$, multiplying by $\sqrt{\mu'(r)}$ gives
$$D_r s(r) - \beta_{r-1} s(r-1) - \beta_r s(r+1) - \bar{c}_0(r)\sqrt{\frac{\mu'(r)}{\mu'(r')}}\, s(r') = \sqrt{\mu'(r)}\, b(r),$$
where $D_r := (r+1)q + (k-r)p + \bar{c}_0(r) - \gamma$ and $\beta_r := \sqrt{(r+1)(k-r-1)pq}$ (with $\beta_{-1} = \beta_{k-1} = 0$). Crucially, $\beta_{r'} = \beta_{r-1}$ and $\beta_{r'-1} = \beta_r$, so the tridiagonal off-diagonals are *exactly* reflection-symmetric!

#### Step 3: Maximum principle for $\delta(r) := s(r) - s(r') > 0$ on $r > (k-1)/2$
Subtracting the $s$-equation at $r'$ from the $s$-equation at $r$ for $r \in I_+ := \{r \in \mathbb{Z} : (k-1)/2 < r \le k-1\}$ gives
$$A_r \delta(r) - \beta_{r-1}\delta(r-1) - \beta_r\delta(r+1) = \big(\sqrt{\mu'(r)} - \sqrt{\mu'(r')}\big) b(r) + (B_r - A_r) s(r'),$$
where
$$A_r := (r+1)q + (k-r)p + \bar{c}_0(r) - \gamma + (1 - \bar{c}_0(r))e^{-J t},$$
$$B_r := (k-r)q + (r+1)p + (1 - \bar{c}_0(r)) - \gamma + \bar{c}_0(r) e^{J t},$$
with $t := 2r + 1 - k \ge 1$ and $\sqrt{\mu'(r)/\mu'(r')} = (p/q)^{t/2} = e^{J t} > 1$.

Observe first that for all $r \in I_+$,
$$B_r - A_r = t(p - q) + (1 - \bar{c}_0(r))(1 - e^{-J t}) + \bar{c}_0(r)(e^{J t} - 1) > 0,$$
a sum of three strictly positive terms, and $\sqrt{\mu'(r)} - \sqrt{\mu'(r')} > 0$, so the entire right-hand side is strictly positive.

Next, we show that the folded operator on $\delta$ over $I_+$ is a strictly diagonally dominant M-matrix. Note the inner boundary of $I_+$:
- If $k$ is odd and $r = \frac{k+1}{2}$, then $r - 1 = \frac{k-1}{2}$ gives $\delta(r-1) = 0$.
- If $k$ is even and $r = \frac{k}{2}$, then $r - 1 = r'$ gives $\delta(r-1) = -\delta(r)$, moving $+\beta_{r-1}\delta(r)$ to the left-hand side (which only *increases* the diagonal dominance!).

For all $r \in I_+$, by completing the square,
$$(r+1)q + (k-r)p - \beta_{r-1} - \beta_r = \frac{1}{2} + \frac{1}{2}\big(\sqrt{(k-r)p} - \sqrt{r q}\big)^2 + \frac{1}{2}\big(\sqrt{(k-r-1)p} - \sqrt{(r+1)q}\big)^2.$$
Moreover, testing $\sigma_0$ in the Rayleigh quotient gives
$$\gamma \le \mathcal{R}_J(\sigma_0) = \mathbb{E}_{\pi_J}[\operatorname{sech}^2(h_0)] = \frac{1}{(2\cosh J)^k} \sum_{m=0}^k \binom{k}{m}\frac{1}{\cosh(J(2m-k))} \le \frac{1}{\cosh^k J}.$$
Hence $A_r - \beta_{r-1} - \beta_r \ge \frac{1}{2} + \frac{1}{2}\delta_*^2 + e^{-J t} - \frac{1}{\cosh^k J}$, where $\delta_* := \sqrt{(k-r)p} - \sqrt{r q}$ (using $\bar{c}_0(r) + (1-\bar{c}_0(r))e^{-Jt} \ge e^{-Jt}$). We verify positivity in all cases:
- For $k = 2$ ($r=1, t=1$, even inner boundary adds $+\beta_0$): $A_1 - \beta_1 > \frac{1}{2} + e^{-J} - \operatorname{sech}^2 J > 0.31 > 0$.
- For $k = 3$ ($r=2, t=2$, odd inner boundary has $\delta(1)=0$): $A_2 - \beta_2 > \frac{1}{2} + e^{-2J} - \operatorname{sech}^3 J > 0.15 > 0$.
- For $k \ge 4$: if $\cosh^k J > 2$, then $\frac{1}{\cosh^k J} < \frac{1}{2}$ so $A_r - \beta_{r-1} - \beta_r > \frac{1}{2} - \frac{1}{2} + e^{-Jt} > 0$. If $\cosh^k J \le 2$, let $x = k\ln\cosh J \in (0, \ln 2]$ so $\cosh^{-k} J = e^{-x}$. Then $\cosh J \le 2^{1/4}$, so $J < 0.61$, where $\ln\cosh J \ge \frac{J^2}{2.2}$, giving $k J^2 \le 2.2 x$ and $J \le \sqrt{0.55 x}$. If $|\delta_*| \ge 1$, then $\frac{1}{2}\delta_*^2 + \frac{1}{2} \ge 1 > e^{-x}$. If $|\delta_*| < 1$, then $t - 1 = k\tanh J - 2\delta_*(\sqrt{(k-r)p}+\sqrt{r q}) \le k\tanh J + 2|\delta_*|\sqrt{k}$, and since $J\tanh J \le 2\ln\cosh J$, $J t \le A(x) + 2|\delta_*|\sqrt{2.2 x}$ where $A(x) = 2x + \sqrt{0.55 x}$. On $[0, 2.5]$ (note $2|\delta_*|\sqrt{2.2 x} \le 2\sqrt{2.2\ln 2} < 2.48$), $e^{-B} \ge 1 - B + 0.23 B^2$, and minimizing the resulting quadratic in $|\delta_*|$ yields
  $$A_r - \beta_{r-1} - \beta_r \ge \frac{1}{2} + e^{-A(x)} - \frac{2.2 x\, e^{-2A(x)}}{0.5 + 2.024 x\, e^{-A(x)}} - e^{-x} > 0.0023 > 0.$$

Because the folded tridiagonal operator on $I_+$ has nonpositive off-diagonals and strictly positive row sums, it is a strictly diagonally dominant M-matrix; since its right-hand side is strictly positive, its unique solution satisfies $\delta(r) > 0$ for all $r \in I_+$, i.e., $s(r) > s(r')$ for all $r > (k-1)/2$. Multiplying by $\sqrt{\mu'(r)} > \sqrt{\mu'(r')}$ gives
$$\mu'(r) u_1(r) > \mu'(r') u_1(r') > 0 \qquad \forall r > \frac{k-1}{2}.$$

#### Step 4: Pairing and sign of $T_1$
In Proposition 1, for leaf $1$ ($u=1, v=0$), $\pi_J(\sigma_{-1})$ assigns total probability $\frac{1}{2}\mu'(r)$ to $(\sigma_0 = +1, |\{i\ge 2 : \sigma_i = +1\}|=r)$ and $\frac{1}{2}\mu'(r)$ to its spin-flip $(\sigma_0 = -1, k-1-r$ pluses$)$, each giving the identical contribution with $2p_+(h_1)p_-(h_1) = 2pq = \frac{1}{2\cosh^2 J}$. Thus
$$T_1 = -\frac{1}{2\cosh^2 J} \sum_{r=0}^{k-1} \mu'(r) u_1(r) B(r), \qquad B(r) := p\, g(r+1) + q\, g(r).$$
For every $r \in \{0,\dots,k-1\}$, using $p + q = 1$ and $u_0(m) = g(m) + g(k-m) > 0$:
$$B(r) + B(k-1-r) = q u_0(r+1) + q u_0(r) + (p - q)\big(g(r+1) + g(k - r)\big).$$
Since $g$ is strictly increasing ($g(r+1) > g(r)$), $g(r+1) + g(k-r) > g(r) + g(k-r) = u_0(r) > 0$, so $B(r) + B(r') > 0$ for all $r$. Furthermore, for every $r \ge \frac{k-1}{2}$:
- If $r \ge k/2$, then $r \ge k - r$, so $2g(r) \ge g(r) + g(k-r) = u_0(r) > 0$, hence $g(r+1) > g(r) > 0$ and $B(r) > 0$.
- If $k$ is odd and $r = \frac{k-1}{2}$, then $r+1 = k-r$, so $2g(r+1) > g(r+1) + g(r) = u_0(r) > 0 \implies g(r+1) > 0$, and $B(r) = q u_0(r) + (p-q)g(r+1) > 0$.

Pairing $r \in I_+$ with $r' = k-1-r$ (and keeping the positive middle term $\mu'(\frac{k-1}{2})u_1(\frac{k-1}{2})B(\frac{k-1}{2}) > 0$ when $k$ is odd), for every $r \in I_+$ we have $\mu'(r)u_1(r) > \mu'(r')u_1(r') > 0$, $B(r) > 0$, and $B(r) + B(r') > 0$, so
$$\mu'(r) u_1(r) B(r) + \mu'(r') u_1(r') B(r') = \big(\mu'(r)u_1(r) - \mu'(r')u_1(r')\big) B(r) + \mu'(r') u_1(r') \big(B(r) + B(r')\big) > 0.$$
Therefore $T_1 < 0$, and combining with Step 1 gives $\frac{d}{dJ}\gamma_{K_{1,k}}(J) = T_0 + k T_1 < 0$. $\square$

*Bibliographic remark:* For uniform couplings on the complete graph $K_n$, Kargin (2011, `arXiv:1103.0327`) proved temperature monotonicity of $\lambda_2$ (note that at $H \neq 0$, Kargin's symmetry step $g_k := \{-f_{n-k}\}$ requires $H = 0$, whereas our zero-field $K_{1,k}$ proof is in the zero-field regime of PC-651).

---

## 4. Theorem 3: Universal Quantitative Bridge-Edge & Forest-Attachment Monotonicity

### Theorem 3
Let $G_1 = (V_1, E_1)$ and $G_2 = (V_2, E_2)$ be disjoint finite simple graphs with arbitrary ferromagnetic couplings $J^{(1)} \in [0,\infty)^{E_1}$ and $J^{(2)} \in [0,\infty)^{E_2}$, and let $G = (V_1 \cup V_2, E_1 \cup E_2 \cup \{e\})$ be formed by adding a single bridge edge $e = (u, v)$ ($u \in V_1, v \in V_2$) with coupling $J \ge 0$. Assume without loss of generality that $\gamma(G_1, J^{(1)}) \le \gamma(G_2, J^{(2)})$, and let $f_1$ be a normalized Fiedler eigenfunction of $-L_{G_1}$ ($\mathbb{E}_{\pi_{G_1}}[f_1] = 0$, $\operatorname{Var}_{\pi_{G_1}}(f_1) = 1$, $\mathcal{E}_{G_1}(f_1, f_1) = \gamma(G_1)$). Then
$$\gamma(G) \le \gamma(G_1) - \frac{\sinh^2 J}{4} \sum_{\sigma_{-u} \in \{\pm 1\}^{V_1 \setminus \{u\}}} \pi_{G_1}(\sigma_{-u}) \frac{(\Delta_u f_1(\sigma_{-u}))^2}{\cosh^2(h_u^0(\sigma_{-u}))\big(\cosh^2(h_u^0(\sigma_{-u})) + \sinh^2 J\big)} \le \min\big(\gamma(G_1), \gamma(G_2)\big),$$
where $h_u^0(\sigma_{-u}) = \sum_{w \in N_{G_1}(u)} J^{(1)}_{uw}\sigma_w$. In particular, for fixed $J^{(1)}, J^{(2)}$ and $J > 0$ on a connected $G_1$ ($|V_1| \ge 2$), the inequality is strict: $\gamma(G) < \min(\gamma(G_1), \gamma(G_2))$.

*Proof.* Define the lifted test function $F(\sigma_{V_1}, \sigma_{V_2}) := f_1(\sigma_{V_1})$. Because $e = (u, v)$ is a bridge and the Hamiltonian has zero external field, the marginal of $\pi_G$ on $V_1$ is *identical* to $\pi_{G_1}$: indeed, writing $Z_2(J) = \sum_{\sigma_{V_2}} \exp(H_2(\sigma_{V_2}) + J\sigma_u\sigma_v)$, spin-flip symmetry $\sigma_{V_2} \mapsto -\sigma_{V_2}$ gives $Z_2(+J) = Z_2(-J) =: Z_2^{\mathrm{eff}}$ independent of $\sigma_u$. Hence $\mathbb{E}_{\pi_G}[F] = \mathbb{E}_{\pi_{G_1}}[f_1] = 0$ and $\operatorname{Var}_{\pi_G}(F) = \operatorname{Var}_{\pi_{G_1}}(f_1) = 1$.

Furthermore, $\Delta_x F = 0$ for every $x \in V_2$, $\Delta_x F = \Delta_x f_1$ for $x \in V_1 \setminus \{u\}$ (with $h_x^G = h_x^0$ independent of $\sigma_{V_2}$), and at $x = u$, $\Delta_u F = \Delta_u f_1$ while $h_u^G = h_u^0 + J\sigma_v$. For any fixed $\sigma_{V_1}$, spin-flip symmetry $\sigma_{V_2} \mapsto -\sigma_{V_2}$ gives $\sum_{\sigma_{V_2} : \sigma_v = +1} e^{H_2(\sigma_{V_2})} = \sum_{\sigma_{V_2} : \sigma_v = -1} e^{H_2(\sigma_{V_2})} = \frac{1}{2}Z_{G_2}$, so $\sum_{\sigma_{V_2}} e^{H_2(\sigma_{V_2}) + J\sigma_u\sigma_v} = Z_{G_2}\cosh J$ and $Z_G = Z_{G_1} Z_{G_2}\cosh J$. Marginalizing $\sigma_u \in \{\pm 1\}$ and summing over $\sigma_{V_2}$ at $(\sigma_{-u}, \sigma_v = \pm 1)$ yields
$$\sum_{\sigma_{V_2} : \sigma_v = \pm 1} \frac{\pi_G(\sigma_{-u}, \sigma_{V_2})}{4\cosh^2(h_u^0 + J\sigma_v)} = \frac{\frac{1}{2}Z_{G_2}}{Z_{G_1}Z_{G_2}\cosh J} e^{H_{1,-u}(\sigma_{-u})} \frac{2\cosh(h_u^0 + J\sigma_v)}{4\cosh^2(h_u^0 + J\sigma_v)} = \pi_{G_1}(\sigma_{-u}) \frac{1}{4\cosh(h_u^0)} \cdot \frac{1}{2\cosh J \cosh(h_u^0 \pm J)}.$$
Summing over $\sigma_v = +1$ and $\sigma_v = -1$ and using the hyperbolic identity
$$\frac{1}{2\cosh J}\left(\frac{1}{\cosh(h + J)} + \frac{1}{\cosh(h - J)}\right) = \frac{1}{2\cosh J}\cdot \frac{2\cosh h \cosh J}{\cosh^2 h \cosh^2 J - \sinh^2 h \sinh^2 J} = \frac{\cosh h}{\cosh^2 h + \sinh^2 J}$$
(since $\cosh^2 h \cosh^2 J - \sinh^2 h \sinh^2 J = \cosh^2 h(1 + \sinh^2 J) - (\cosh^2 h - 1)\sinh^2 J = \cosh^2 h + \sinh^2 J$), the $u$-term in $\mathcal{E}_G(F, F)$ becomes
$$\frac{1}{4}\sum_{\sigma_{-u}} \pi_{G_1}(\sigma_{-u}) \frac{(\Delta_u f_1(\sigma_{-u}))^2}{\cosh^2(h_u^0) + \sinh^2 J}.$$
Subtracting this from $\mathcal{E}_{G_1}(f_1, f_1) = \gamma(G_1)$ (whose $u$-term has $\frac{1}{\cosh^2(h_u^0)}$) gives
$$\gamma(G) \le \mathcal{E}_G(F, F) = \gamma(G_1) - \frac{\sinh^2 J}{4} \sum_{\sigma_{-u}} \pi_{G_1}(\sigma_{-u}) \frac{(\Delta_u f_1(\sigma_{-u}))^2}{\cosh^2(h_u^0)\big(\cosh^2(h_u^0) + \sinh^2 J\big)},$$
proving the theorem. When $G_1$ is connected with $|V_1| \ge 2$ and positive couplings, Lemma 0 gives $\Delta_u f_1 > 0$ everywhere, so the subtraction is strictly positive for every $J > 0$. $\square$

### Corollary 3.1 (Forest Attachment)
Attaching any finite tree or forest $T$ with arbitrary ferromagnetic couplings to any finite graph $(G_0, J_0)$ along bridge edges never increases the spectral gap: $\gamma(G_0 \cup T) \le \gamma(G_0)$.

---

## 5. Theorem 4: Metzler Gradient Operator and Certified Single-Endpoint Obstructions

### Theorem 4 (Metzler Gradient Intertwining and Single-Endpoint Obstructions)
1. **Metzler Intertwining:** On any finite graph $G=(V,E)$ with $J \in [0,\infty)^E$, define the state space $\mathcal{D} = \{(x, \sigma_{-x}) : x \in V, \sigma_{-x} \in \{\pm 1\}^{V\setminus\{x\}}\}$ (size $n 2^{n-1}$) and the discrete gradient operator $(\Delta f)(x, \sigma_{-x}) := \Delta_x f(\sigma_{-x})$. Then $\Delta (L f) = \mathcal{M}(J)(\Delta f)$, where $\mathcal{M}(J)$ is the $n 2^{n-1} \times n 2^{n-1}$ matrix with entries:
   - for $y \neq x$, off-diagonal coupling rate $c_{\min}(x, y, \sigma_{-x}) := \min\big(c_y(\sigma^{+x}), c_y(\sigma^{-x})\big) \ge 0$ from $(x, \sigma_{-x})$ to $(x, (\sigma^y)_{-x})$;
   - when $J_{xy} > 0$, off-diagonal jump rate $w_{xy}(\sigma_{-x}) := |c_y(\sigma^{+x}) - c_y(\sigma^{-x})| > 0$ from $(x, \sigma_{-x})$ to $(y, (\sigma^{x \leftarrow -\sigma_y})_{-y})$;
   - diagonal entry $-1 - \sum_{y \neq x} c_{\min}(x, y, \sigma_{-x})$ (so row sums are $\le -1 + \sum_{y \sim x} w_{xy}$).
   Hence $\mathcal{M}(J)$ is Metzler (all off-diagonal entries $\ge 0$), and for connected $G$ with $J > 0$, its top eigenvalue is $-\gamma(J)$ with strictly positive right Perron–Frobenius eigenvector $\Delta f$.

   *Proof.* Direct computation of $(Lf)(\sigma^{+x}) - (Lf)(\sigma^{-x})$: the $x$-term simplifies to $-\Delta_x f(\sigma_{-x})$ because $c_x(\sigma^{+x}) + c_x(\sigma^{-x}) = 1$. For $y \neq x$, writing $c_y(\sigma^{+x}) = c_{\min} + w_{xy}\mathbf{1}_{\{\sigma_y = -1\}}$ and $c_y(\sigma^{-x}) = c_{\min} + w_{xy}\mathbf{1}_{\{\sigma_y = +1\}}$ (by ferromagnetic monotonicity of $c_y$), the $c_{\min}$ part yields $c_{\min}\big(\Delta_x f(\sigma^y_{-x}) - \Delta_x f(\sigma_{-x})\big)$ and the remaining $w_{xy}$ part telescopes to $w_{xy}\,\Delta_y f((\sigma^{x \leftarrow -\sigma_y})_{-y})$. $\square$

2. **Certified Obstructions to Pointwise/Single-Vertex Monotonicity:**
   Decomposing the Hellmann–Feynman derivative in Proposition 1 by endpoint vertex, write $\frac{\partial \gamma}{\partial J_{uv}} = D^{(u)}_{uv} + D^{(v)}_{uv}$, where $D^{(x)}_{xy} := \langle f, (-\partial K_x/\partial J_{xy})f \rangle_{\pi_J}$, and let $T_x := \sum_{y \sim x} J_{xy} D^{(x)}_{xy}$ be the single-vertex temperature contribution. Using 50-digit arbitrary-precision `mpmath` arithmetic (residual $\|S\psi - \gamma\psi\|_\infty < 2 \times 10^{-50}$, verified in `verify_pc651.py`):
   - **(a) Heterogeneous Star $K_{1,3}$:** With center $0$ and couplings $J_{01} = 0.3, J_{02} = 0.7, J_{03} = 1.2$, the spectral gap is $\gamma \approx 0.132845482118218114$, and for edge $(0, 2)$,
     $$D^{(0)}_{02} \approx +9.12019431231510543 \times 10^{-3} > 0, \qquad D^{(2)}_{02} \approx -8.53444907076174913 \times 10^{-2} < 0, \qquad \frac{\partial \gamma}{\partial J_{02}} \approx -7.62242963953023859 \times 10^{-2} < 0.$$
   - **(b) Clique-plus-Leaf ($n = 5$):** On the 5-vertex graph with $K_3$ on $\{2,3,4\}$ ($J_C = 2$), center $0$ connected to $\{2,3,4\}$ ($J_{0w} = 1$), and leaf $1$ connected to $0$ ($J_{01} = 0.1$), the spectral gap is $\gamma \approx 5.33479264533149715 \times 10^{-5}$ and the center-endpoint term on the bridge edge $(0, 1)$ is strictly positive ($D^{(0)}_{01} \approx +3.96165250627229884 \times 10^{-6} > 0$) while $D^{(1)}_{01} \approx -4.77676307823429389 \times 10^{-6}$ and $\partial \gamma / \partial J_{01} \approx -8.15110571961995051 \times 10^{-7} < 0$.
   - **(c) Positive Single-Vertex Temperature Sum $T_x > 0$:** On the 6-vertex graph with edges $E = \{(0,1),(0,2),(0,3),(2,4),(2,5),(1,2),(1,4),(1,5),(4,5)\}$ and exact decimal couplings $J = (0.87, 0.19, 1.8, 1.12, 0.26, 0.21, 0.27, 2.33, 0.57)$, the spectral gap is $\gamma \approx 7.18110307994094 \times 10^{-3}$ and vertex $0$ has strictly positive single-vertex temperature contribution
     $$T_0 \approx +7.71517568705371 \times 10^{-4} > 0, \qquad \text{while} \qquad \sum_{x=0}^5 T_x \approx -4.10664476421215 \times 10^{-2} < 0.$$

   These certified obstructions prove that **neither** single-endpoint derivatives $D^{(x)}_{xy} \le 0$ **nor** single-vertex temperature derivatives $T_x \le 0$ hold in general, explaining why proving edgewise monotonicity on heterogeneous trees and general graphs with $\Delta(G) \ge 3$ requires balancing opposing contributions across adjacent vertices (as achieved for uniform stars in Theorem 2).

---

## 6. Scope and Open Frontier

- **Proved here:**
  - Universal monotonicity of $\mathbb{E}_{\pi_J}[\operatorname{sech}^2(h_x)]$ and linear-mode Rayleigh quotients on all finite graphs (Theorem 1 & Corollaries 1.1–1.2);
  - Full heterogeneous edgewise monotonicity of the alternating block heat-bath gap on all stars $K_{1,k}$ (Corollary 1.3);
  - Strict continuous-time temperature monotonicity on all uniform stars $K_{1,k}$ (Theorem 2);
  - Universal quantitative bridge-edge and forest-attachment monotonicity (Theorem 3 & Corollary 3.1);
  - Metzler gradient representation and 50-digit certified single-endpoint/single-vertex obstructions (Theorem 4).
- **Still open for full PC-651:** Proving $\partial \gamma / \partial J_e \le 0$ for arbitrary heterogeneous couplings on graphs of maximum degree $\Delta(G) \ge 3$ (starting with heterogeneous $K_{1,3}$ and general trees). Exhaustive numerical checks on all 21 connected 5-vertex graphs and structured 6- and 7-vertex graphs in `verify_pc651.py` found zero counterexamples.
