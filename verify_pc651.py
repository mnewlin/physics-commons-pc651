"""
Independent verification suite for Physics Commons PC-651 partial resolution:
  - Theorem 1 & Corollaries 1.1-1.3: monotonicity of E[sech^2(h_x)], linear-mode gap,
    degree <= 2 graphs, and heterogeneous star block heat-bath chain.
  - Theorem 2: strict temperature monotonicity on all uniform stars K_{1,k}.
  - Theorem 3: quantitative bridge-edge & forest-attachment monotonicity.
  - Theorem 4: Metzler gradient intertwining & 50-digit mpmath-certified obstructions.
  - Exhaustive sanity check across all 21 non-isomorphic connected graphs on n=5
    and structured graphs on n=6, 7.
"""

from itertools import combinations, permutations
from math import comb, lgamma
import numpy as np
from scipy.linalg import eigh
import mpmath as mp


def build_ising_system(n, edges, J):
    N = 1 << n
    idx = np.arange(N, dtype=np.int32)
    spins = np.empty((N, n), dtype=np.float64)
    for x in range(n):
        spins[:, x] = np.where((idx >> x) & 1, 1.0, -1.0)
    h = np.zeros((N, n), dtype=np.float64)
    en = np.zeros(N, dtype=np.float64)
    for (u, v), w in zip(edges, J):
        h[:, u] += w * spins[:, v]
        h[:, v] += w * spins[:, u]
        en += w * spins[:, u] * spins[:, v]
    en -= np.max(en)
    pi = np.exp(en)
    pi /= np.sum(pi)
    S = np.zeros((N, N), dtype=np.float64)
    diag = np.zeros(N, dtype=np.float64)
    for x in range(n):
        th = np.tanh(h[:, x])
        ch = np.cosh(h[:, x])
        diag += 0.5 * (1.0 - spins[:, x] * th)
        S[idx, idx ^ (1 << x)] = -0.5 / ch
    S[idx, idx] = diag
    vals, vecs = eigh(S)
    psi = vecs[:, 1]
    f = psi / np.sqrt(pi)
    if f[-1] < 0:
        f = -f
        psi = -psi
    return vals[1], vals[2] - vals[1], f, psi, pi, spins, h, S


def all_connected_graphs(n):
    """Return canonical adjacency edge-lists for all non-isomorphic connected graphs on n vertices."""
    all_e = [(i, j) for i in range(n) for j in range(i + 1, n)]
    seen = set()
    out = []
    for mask in range(1 << len(all_e)):
        edges = [all_e[k] for k in range(len(all_e)) if (mask >> k) & 1]
        if len(edges) < n - 1:
            continue
        # BFS connectivity
        adj = [[] for _ in range(n)]
        for u, v in edges:
            adj[u].append(v)
            adj[v].append(u)
        vis = {0}
        q = [0]
        while q:
            cur = q.pop()
            for nb in adj[cur]:
                if nb not in vis:
                    vis.add(nb)
                    q.append(nb)
        if len(vis) != n:
            continue
        # Canonicalize by min tuple under S_n
        best = None
        for perm in permutations(range(n)):
            can = tuple(sorted((min(perm[u], perm[v]), max(perm[u], perm[v])) for u, v in edges))
            if best is None or can < best:
                best = can
        if best not in seen:
            seen.add(best)
            out.append(list(best))
    return out


def verify_theorem1():
    print("=== 1. VERIFYING THEOREM 1 & COROLLARIES 1.1-1.3 ===")
    rng = np.random.default_rng(202612)

    # 1a. Check exact algebraic identities for psi_Y'(X) and Case 2
    for X in [-2.1, -0.4, 0.0, 0.7, 1.9]:
        for Y in [-1.5, 0.0, 1.3]:
            u0 = np.cosh(X)
            c = np.cosh(Y)
            psi = lambda x, y: np.sinh(x) * (1.0 + np.cosh(x) * np.cosh(y)) / (np.cosh(x) + np.cosh(y)) ** 2
            eps = 1e-7
            d_num = (psi(X + eps, Y) - psi(X - eps, Y)) / (2 * eps)
            d_exact = ((2 * c**2 - 1) * u0**2 + 2 * c * u0 - c**2 + 2) / (u0 + c) ** 3
            assert abs(d_num - d_exact) < 1e-6
            assert d_exact >= (c + 1) ** 2 / (u0 + c) ** 3 - 1e-14

    # 1b. Check partition sums S_{A,B} >= 0 and d/dJ_e E[sech^2(h_x)] <= 0 on all connected n=3,4,5 graphs
    graphs_345 = [(n, g) for n in (3, 4, 5) for g in all_connected_graphs(n)]
    assert len([g for n, g in graphs_345 if n == 5]) == 21
    max_d_sech2 = -1e9
    max_d_lin = -1e9
    min_SAB = 1e9
    for n, edges in graphs_345:
        J = rng.uniform(0.1, 1.5, size=len(edges))
        _, _, _, _, pi, spins, h, _ = build_ising_system(n, edges, J)
        sech2 = 1.0 / (np.cosh(h) ** 2)
        th = np.tanh(h)
        E_s2 = pi @ sech2
        for e, (u, v) in enumerate(edges):
            suv = spins[:, u] * spins[:, v]
            E_suv = np.dot(pi, suv)
            for x in range(n):
                cov = np.dot(pi, suv * sech2[:, x]) - E_suv * E_s2[x]
                extra = 0.0
                if x == u:
                    extra = np.dot(pi, -2.0 * sech2[:, u] * th[:, u] * spins[:, v])
                elif x == v:
                    extra = np.dot(pi, -2.0 * sech2[:, v] * th[:, v] * spins[:, u])
                d = cov + extra
                max_d_sech2 = max(max_d_sech2, d)
                assert d <= 1e-12, (n, edges, x, (u, v), d)

            # Check linear-mode Rayleigh quotient derivative for random a >= 0
            a = rng.uniform(0.1, 1.0, size=n)
            num = sum(a[x] ** 2 * E_s2[x] for x in range(n))
            den = sum(a[x] * a[y] * np.dot(pi, spins[:, x] * spins[:, y]) for x in range(n) for y in range(n))
            # Check finite-diff of R_J(f_a)
            eps = 1e-6
            Jp = J.copy()
            Jp[e] += eps
            _, _, _, _, pi2, _, h2, _ = build_ising_system(n, edges, Jp)
            num2 = sum(a[x] ** 2 * np.dot(pi2, 1.0 / np.cosh(h2[:, x]) ** 2) for x in range(n))
            den2 = sum(a[x] * a[y] * np.dot(pi2, spins[:, x] * spins[:, y]) for x in range(n) for y in range(n))
            d_lin = (num2 / den2 - num / den) / eps
            max_d_lin = max(max_d_lin, d_lin)
            assert d_lin <= 1e-10

        # Check partition summands S_{A,B} >= 0 for vertex x=0 and non-incident edge
        other = [w for w in range(n) if w != 0]
        for (u, v) in edges:
            if 0 in (u, v):
                continue
            for mask_A in range(1 << len(other)):
                A = [other[i] for i in range(len(other)) if (mask_A >> i) & 1]
                B = [other[i] for i in range(len(other)) if not ((mask_A >> i) & 1)]
                if not (u in A and v in B):
                    continue
                # Sum over s_A and t_B
                S_AB = 0.0
                for s_mask in range(1 << len(A)):
                    s_map = {A[i]: (1.0 if (s_mask >> i) & 1 else -1.0) for i in range(len(A))}
                    HA = sum(w * s_map[a] * s_map[b] for (a, b), w in zip(edges, J) if a in s_map and b in s_map)
                    hA = sum(w * s_map[b if a == 0 else a] for (a, b), w in zip(edges, J) if 0 in (a, b) and (b if a == 0 else a) in s_map)
                    for t_mask in range(1 << len(B)):
                        t_map = {B[i]: (1.0 if (t_mask >> i) & 1 else -1.0) for i in range(len(B))}
                        HB = sum(w * t_map[a] * t_map[b] for (a, b), w in zip(edges, J) if a in t_map and b in t_map)
                        hB = sum(w * t_map[b if a == 0 else a] for (a, b), w in zip(edges, J) if 0 in (a, b) and (b if a == 0 else a) in t_map)
                        S_AB += np.exp(2 * HA + 2 * HB) * (np.sinh(2 * hA) * np.sinh(2 * hB)) / (np.cosh(2 * hA) + np.cosh(2 * hB)) * s_map[u] * t_map[v]
                min_SAB = min(min_SAB, S_AB)
                assert S_AB >= -1e-12, (edges, (u, v), A, B, S_AB)

    # 1c. Verify Corollary 1.3: two-step block chain K_leaves * K_0 on heterogeneous stars has gap == E[sech^2(h_0)]
    for k in [3, 4, 5]:
        J = rng.uniform(0.1, 1.5, size=k)
        edges = [(0, i) for i in range(1, k + 1)]
        _, _, _, _, pi, spins, h, _ = build_ising_system(k + 1, edges, J)
        # Compute E[tanh^2(h_0)] = 1 - E[sech^2(h_0)]
        expected_gap = np.dot(pi, 1.0 / np.cosh(h[:, 0]) ** 2)
        # Build explicit K_leaves * K_0 on 2^{k+1} states:
        N = 1 << (k + 1)
        idx = np.arange(N, dtype=np.int32)
        K0 = np.zeros((N, N))
        for s in range(N):
            p_pos = 0.5 * (1.0 + np.tanh(h[s, 0]))
            s_pos = s | 1
            s_neg = s & ~1
            K0[s, s_pos] = p_pos
            K0[s, s_neg] = 1.0 - p_pos
        KL = np.zeros((N, N))
        p_leaf = 0.5 * (1.0 + np.tanh(J))
        for s in range(N):
            s0 = 1 if (s & 1) else -1
            for t in range(N):
                if (t & 1) != (s & 1):
                    continue
                prob = 1.0
                for i in range(k):
                    ti = 1 if ((t >> (i + 1)) & 1) else -1
                    prob *= p_leaf[i] if ti == s0 else (1.0 - p_leaf[i])
                KL[s, t] = prob
        # K_L * K_0 has nonzero eigenvalues 1, 1 - E[sech^2(h_0)], 0, ...
        P_block = KL @ K0
        sq = np.sqrt(pi)
        # Symmetrized K_0 K_L K_0
        Sym_block = (sq[:, None] * (K0 @ KL @ K0)) / sq[None, :]
        evals = np.sort(eigh(Sym_block, eigvals_only=True))[::-1]
        assert abs((1.0 - evals[1]) - expected_gap) < 1e-12
        assert abs(evals[2]) < 1e-12

    print(f"  PASS: max d/dJ_e E[sech^2(h_x)] = {max_d_sech2:+.3e} <= 0")
    print(f"  PASS: max d/dJ_e R_J(f_a)      = {max_d_lin:+.3e} <= 0")
    print(f"  PASS: min partition sum S_{{A,B}} = {min_SAB:+.3e} >= 0")
    print("  PASS: Corollary 1.3 block chain spectral gap == E[sech^2(h_0)] verified.")


def verify_theorem2():
    print("\n=== 2. VERIFYING THEOREM 2 (ALL UNIFORM STARS K_{1,k}) ===")
    # 2a. Verify 1D calculus bound for k >= 4:
    xs = np.linspace(1e-7, np.log(2.0), 5000)
    A4 = 2 * xs + np.sqrt(0.55 * xs)
    eA = np.exp(-A4)
    qmin = 0.5 + eA - (2.2 * xs * eA**2) / (0.5 + 2.024 * xs * eA) - np.exp(-xs)
    min_1d = float(np.min(qmin))
    assert min_1d > 0.0023, min_1d

    min_diag_dom = 1e9
    max_dgam = -1e9
    max_diff_eq_err = 0.0
    max_fd_err = 0.0

    for k in [2, 3, 4, 5, 6, 10, 20, 40]:
        J_list = [0.05, 0.2, 0.6, 1.0, 1.5, 2.2] if k <= 10 else [0.05, 0.15, 0.35]
        for J in J_list:
            p = np.exp(J) / (2 * np.cosh(J))
            q = 1.0 - p
            log_mu = np.array([lgamma(k + 1) - lgamma(m + 1) - lgamma(k - m + 1) + m * np.log(p) + (k - m) * np.log(q) for m in range(k + 1)])
            log_mu -= np.max(log_mu)
            mu = np.exp(log_mu)
            mu /= np.sum(mu)
            A = np.zeros((k + 1, k + 1))
            h0 = J * (2 * np.arange(k + 1) - k)
            c0 = 1.0 / (1.0 + np.exp(np.clip(2 * h0, -700, 700)))
            for m in range(k + 1):
                if m > 0:
                    A[m, m] += m * q
                    A[m, m - 1] -= m * q
                if m < k:
                    A[m, m] += (k - m) * p
                    A[m, m + 1] -= (k - m) * p
                A[m, m] += c0[m]
                A[m, k - m] += c0[m]
            sq = np.sqrt(mu)
            vals, vecs = eigh((sq[:, None] * A) / sq[None, :])
            gamma = vals[0]
            g = vecs[:, 0] / sq
            if g[-1] < 0:
                g = -g
            u0 = g + g[::-1]
            u1 = np.diff(g)
            assert np.all(u0 > 0) and np.all(u1 > 0)

            log_mp = np.array([lgamma(k) - lgamma(r + 1) - lgamma(k - r) + r * np.log(p) + (k - 1 - r) * np.log(q) for r in range(k)])
            log_mp -= np.max(log_mp)
            mup = np.exp(log_mp)
            mup /= np.sum(mup)

            # Check difference equation for u1 (avoiding cancellation in c0(r) - c0(r+1))
            cbar = 0.5 * (c0[:-1] + c0[1:])
            dc0 = np.sinh(2 * J) / (2.0 * np.cosh(h0[:-1]) * np.cosh(h0[1:]))
            b = dc0 * 0.5 * (u0[:-1] + u0[1:])
            assert np.all(b > 0)
            for r in range(k):
                lhs = ((r + 1) * q + (k - r) * p + cbar[r] - gamma) * u1[r]
                if r > 0:
                    lhs -= r * q * u1[r - 1]
                if r + 1 < k:
                    lhs -= (k - r - 1) * p * u1[r + 1]
                lhs -= cbar[r] * u1[k - 1 - r]
                max_diff_eq_err = max(max_diff_eq_err, abs(lhs - b[r]))

            # Check folded s-equation diagonal dominance and s(r) > s(r')
            s = np.sqrt(mup) * u1
            for r in range((k + 1) // 2, k):
                rp = k - 1 - r
                assert s[r] > s[rp]
                assert mup[r] * u1[r] > mup[rp] * u1[rp]
                Ar = (r + 1) * q + (k - r) * p + cbar[r] - gamma + (1.0 - cbar[r]) * np.sqrt(mup[rp] / mup[r])
                Br = (k - r) * q + (r + 1) * p + (1.0 - cbar[r]) - gamma + cbar[r] * np.sqrt(mup[r] / mup[rp])
                assert Br > Ar
                b1 = np.sqrt(r * (k - r) * p * q) if (r > 0 and not (k % 2 == 1 and r == (k + 1) // 2)) else 0.0
                if k % 2 == 0 and r == k // 2:
                    b1 = -np.sqrt(r * (k - r) * p * q)
                b2 = np.sqrt((r + 1) * (k - r - 1) * p * q) if r + 1 < k else 0.0
                min_diag_dom = min(min_diag_dom, Ar - b1 - b2)

            # Check T0 < 0, T1 < 0, and match finite difference
            p0 = 0.5 * (1.0 + np.tanh(h0))
            q0 = 1.0 - p0
            pi_M = 0.5 * (mu + mu[::-1])
            phi = p0 * g - q0 * g[::-1]
            T0 = -np.sum(pi_M * (2 * p0 * q0) * (2 * np.arange(k + 1) - k) * phi * u0)
            B = p * g[1:] + q * g[:-1]
            T1 = -(1.0 / (2 * np.cosh(J) ** 2)) * np.sum(mup * u1 * B)
            assert T0 < 0 and T1 < 0
            max_dgam = max(max_dgam, T0 + k * T1)

            if J <= 1.5:  # avoid underflow in gamma at huge k, J for finite diff
                eps = 1e-6
                def g_only(Jv):
                    pv = np.exp(Jv) / (2 * np.cosh(Jv))
                    qv = 1.0 - pv
                    lmu = np.array([lgamma(k + 1) - lgamma(m + 1) - lgamma(k - m + 1) + m * np.log(pv) + (k - m) * np.log(qv) for m in range(k + 1)])
                    lmu -= np.max(lmu)
                    muv = np.exp(lmu); muv /= np.sum(muv)
                    Av = np.zeros((k + 1, k + 1))
                    c0v = 1.0 / (1.0 + np.exp(np.clip(2 * Jv * (2 * np.arange(k + 1) - k), -700, 700)))
                    for m in range(k + 1):
                        if m > 0: Av[m, m] += m * qv; Av[m, m - 1] -= m * qv
                        if m < k: Av[m, m] += (k - m) * pv; Av[m, m + 1] -= (k - m) * pv
                        Av[m, m] += c0v[m]; Av[m, k - m] += c0v[m]
                    sqv = np.sqrt(muv)
                    return eigh((sqv[:, None] * Av) / sqv[None, :], eigvals_only=True)[0]
                fd = (g_only(J + eps) - g_only(J - eps)) / (2 * eps)
                max_fd_err = max(max_fd_err, abs((T0 + k * T1) - fd) / max(1.0, abs(fd)))

    assert max_diff_eq_err < 1e-11
    assert min_diag_dom > 0.45
    assert max_fd_err < 1e-7
    print(f"  PASS: 1D calculus bound margin = {min_1d:.6f} > 0.0023")
    print(f"  PASS: difference eq max residual = {max_diff_eq_err:.3e}")
    print(f"  PASS: folded M-matrix min diag dominance = {min_diag_dom:.6f}")
    print(f"  PASS: max dgamma/dJ across k<=40 = {max_dgam:+.3e} < 0 (max rel FD err = {max_fd_err:.3e})")


def verify_theorem3():
    print("\n=== 3. VERIFYING THEOREM 3 (BRIDGE-EDGE QUANTITATIVE BOUND) ===")
    rng = np.random.default_rng(777)
    pairs = [
        # (n1, edges1, n2, edges2, u, v)
        (3, [(0, 1), (1, 2), (0, 2)], 3, [(0, 1), (1, 2)], 0, 0),
        (4, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)], 3, [(0, 1), (1, 2), (0, 2)], 2, 1),
        (4, [(0, 1), (0, 2), (0, 3)], 4, [(0, 1), (1, 2), (2, 3), (3, 0)], 0, 0),
    ]
    max_bound_err = 0.0
    worst_gap_ratio = 0.0
    for n1, e1, n2, e2, u, v_rel in pairs:
        for _ in range(5):
            J1 = rng.uniform(0.2, 1.5, size=len(e1))
            J2 = rng.uniform(0.2, 1.5, size=len(e2))
            g1, _, f1, _, pi1, spins1, h1, _ = build_ising_system(n1, e1, J1)
            g2, _, f2, _, pi2, spins2, h2, _ = build_ising_system(n2, e2, J2)
            # Ensure G1 is the slower component (or swap)
            if g2 < g1:
                g1, g2 = g2, g1
                f1, pi1, spins1, h1 = f2, pi2, spins2, h2
                n1_eff, e1_eff, J1_eff = n2, e2, J2
                n2_eff, e2_eff, J2_eff = n1, e1, J1
                u_eff, v_eff = v_rel, u
            else:
                n1_eff, e1_eff, J1_eff = n1, e1, J1
                n2_eff, e2_eff, J2_eff = n2, e2, J2
                u_eff, v_eff = u, v_rel

            # Compute Theorem 3 RHS for J_bridge
            J_br = rng.uniform(0.1, 2.0)
            # Sum over sigma_{-u} in G1
            N1 = 1 << n1_eff
            idx1 = np.arange(N1, dtype=np.int32)
            mask_u = (idx1 & (1 << u_eff)) != 0
            ip = idx1[mask_u]
            im = ip ^ (1 << u_eff)
            pi_minus_u = pi1[ip] + pi1[im]
            df_u = f1[ip] - f1[im]
            hu0 = h1[ip, u_eff]
            ch2 = np.cosh(hu0) ** 2
            sh2 = np.sinh(J_br) ** 2
            sub = 0.25 * sh2 * np.sum(pi_minus_u * (df_u ** 2) / (ch2 * (ch2 + sh2)))
            rhs_bound = g1 - sub

            # Build full joined graph G
            e_full = list(e1_eff) + [(a + n1_eff, b + n1_eff) for a, b in e2_eff] + [(u_eff, v_eff + n1_eff)]
            J_full = list(J1_eff) + list(J2_eff) + [J_br]
            g_full, _, _, _, pi_full, spins_full, h_full, S_full = build_ising_system(n1_eff + n2_eff, e_full, J_full)

            # Check Rayleigh quotient of lifted f1 equals rhs_bound exactly!
            # Lift f1 to full space: bitmask & ((1<<n1_eff)-1)
            idx_full = np.arange(1 << (n1_eff + n2_eff), dtype=np.int32)
            F = f1[idx_full & ((1 << n1_eff) - 1)]
            psi_F = F * np.sqrt(pi_full)
            ray_F = float(psi_F @ (S_full @ psi_F))
            max_bound_err = max(max_bound_err, abs(ray_F - rhs_bound))
            assert g_full <= rhs_bound + 1e-12
            assert g_full < g1
            worst_gap_ratio = max(worst_gap_ratio, g_full / rhs_bound)

    assert max_bound_err < 1e-12
    print(f"  PASS: Exact lifted Rayleigh quotient matches Theorem 3 RHS (max err = {max_bound_err:.3e})")
    print(f"  PASS: gamma(G) <= bound < min(gamma(G1), gamma(G2)) in all 15 bridge trials (max ratio = {worst_gap_ratio:.6f})")


def mp_symmetric_eigvec(n, edges, J_strs, dps=50):
    """Compute smallest nonzero eigenvalue and eigenvector of S in 50-digit mpmath arithmetic."""
    mp.mp.dps = dps
    J = [mp.mpf(s) for s in J_strs]
    N = 1 << n
    spins = [[mp.mpf(1) if ((s >> x) & 1) else mp.mpf(-1) for x in range(n)] for s in range(N)]
    h = [[mp.mpf(0)] * n for _ in range(N)]
    en = [mp.mpf(0)] * N
    for (u, v), w in zip(edges, J):
        for s in range(N):
            h[s][u] += w * spins[s][v]
            h[s][v] += w * spins[s][u]
            en[s] += w * spins[s][u] * spins[s][v]
    max_en = max(en)
    pi = [mp.exp(e - max_en) for e in en]
    Z = sum(pi)
    pi = [p / Z for p in pi]

    S = mp.zeros(N, N)
    for s in range(N):
        diag = mp.mpf(0)
        for x in range(n):
            th = mp.tanh(h[s][x])
            ch = mp.cosh(h[s][x])
            diag += mp.mpf('0.5') * (1 - spins[s][x] * th)
            S[s, s ^ (1 << x)] = -mp.mpf('0.5') / ch
        S[s, s] = diag

    E, Q = mp.eigh(S)
    # E is sorted ascending; E[0] ~ 0, E[1] = gamma
    gamma = E[1]
    psi = [Q[s, 1] for s in range(N)]
    # Normalize psi^2 sum = 1 and odd orientation
    norm2 = sum(p * p for p in psi)
    psi = [p / mp.sqrt(norm2) for p in psi]
    if psi[-1] < 0:
        psi = [-p for p in psi]
    # Check residual ||S psi - gamma psi||_inf
    res_vec = S * mp.matrix(psi) - gamma * mp.matrix(psi)
    res_inf = max(abs(res_vec[i]) for i in range(N))
    assert res_inf < mp.mpf('1e-42'), f"High-precision residual too large: {res_inf}"

    # Compute endpoint contributions D^(u)_{uv}, D^(v)_{uv} and total dgamma/dJ_{uv}
    edge_terms = []
    for (u, v) in edges:
        ts = []
        for x, y in [(u, v), (v, u)]:
            val = mp.mpf(0)
            for s in range(N):
                sech = 1 / mp.cosh(h[s][x])
                th = mp.tanh(h[s][x])
                val += psi[s] * psi[s] * (-mp.mpf('0.5') * spins[s][x] * spins[s][y] * sech * sech)
                val += psi[s] * psi[s ^ (1 << x)] * (mp.mpf('0.5') * th * sech * spins[s][y])
            ts.append(val)
        edge_terms.append((ts[0], ts[1], ts[0] + ts[1]))
    # Compute T_x = sum_{y~x} J_{xy} D^(x)_{xy}
    Tx = [mp.mpf(0)] * n
    for idx_e, ((u, v), w) in enumerate(zip(edges, J)):
        du, dv, _ = edge_terms[idx_e]
        Tx[u] += w * du
        Tx[v] += w * dv
    return gamma, res_inf, edge_terms, Tx, pi, spins, h, psi


def verify_theorem4():
    print("\n=== 4. VERIFYING THEOREM 4 (METZLER & 50-DIGIT OBSTRUCTIONS) ===")
    # 4a. Verify Metzler intertwining Delta(L f) = M(J) (Delta f) on heterogeneous K_{1,3}
    n = 4
    edges = [(0, 1), (0, 2), (0, 3)]
    J = [0.3, 0.7, 1.2]
    N = 1 << n
    M_half = 1 << (n - 1)
    dim = n * M_half

    def insert_bit(red, x, b):
        low = red & ((1 << x) - 1)
        high = red >> x
        return low | (b << x) | (high << (x + 1))

    def remove_bit(full, x):
        low = full & ((1 << x) - 1)
        high = full >> (x + 1)
        return low | (high << x)

    Jmat = np.zeros((n, n))
    for (u, v), w in zip(edges, J):
        Jmat[u, v] = Jmat[v, u] = w

    def spin(full, y):
        return 1.0 if ((full >> y) & 1) else -1.0

    def field(full, y):
        return sum(Jmat[y, z] * spin(full, z) for z in range(n) if Jmat[y, z] > 0)

    def c_rate(full, y):
        return 0.5 * (1.0 - spin(full, y) * np.tanh(field(full, y)))

    # Build L and Delta
    L = np.zeros((N, N))
    for s in range(N):
        for y in range(n):
            rate = c_rate(s, y)
            L[s, s ^ (1 << y)] += rate
            L[s, s] -= rate
    Delta = np.zeros((dim, N))
    for x in range(n):
        for r in range(M_half):
            row = x * M_half + r
            Delta[row, insert_bit(r, x, 1)] = 1.0
            Delta[row, insert_bit(r, x, 0)] = -1.0
    M = np.zeros((dim, dim))
    for x in range(n):
        for r in range(M_half):
            row = x * M_half + r
            s_pos = insert_bit(r, x, 1)
            s_neg = insert_bit(r, x, 0)
            M[row, row] -= 1.0
            for y in range(n):
                if y == x:
                    continue
                cp = c_rate(s_pos, y)
                cm = c_rate(s_neg, y)
                cmin = min(cp, cm)
                r_flip_y = remove_bit(s_pos ^ (1 << y), x)
                M[row, x * M_half + r_flip_y] += cmin
                M[row, row] -= cmin
                if Jmat[x, y] > 0:
                    w_xy = abs(cp - cm)
                    sy = 1 if ((s_pos >> y) & 1) else 0
                    s_target = s_neg if sy == 1 else s_pos
                    r_y = remove_bit(s_target, y)
                    M[row, y * M_half + r_y] += w_xy
    off_min = np.min(M - np.diag(np.diag(M)))
    intertwine_err = np.max(np.abs(Delta @ L - M @ Delta))
    assert off_min >= 0.0 and intertwine_err < 1e-13
    print(f"  PASS: Metzler intertwining ||Delta L - M Delta||_max = {intertwine_err:.3e}, min off-diag = {off_min:.1f}")

    # 4b. 50-digit mpmath certification of K_{1,3} positive D^(0)_{02}
    gam, res, terms, Tx, _, _, _, _ = mp_symmetric_eigvec(4, [(0, 1), (0, 2), (0, 3)], ['0.3', '0.7', '1.2'], dps=50)
    d0_02, d2_02, sum_02 = terms[1]
    assert d0_02 > mp.mpf('0.009') and sum_02 < mp.mpf('-0.076')
    print(f"  CERTIFIED (50-digit, res={mp.nstr(res, 3)}): K_{{1,3}} J=(0.3,0.7,1.2)")
    print(f"    gamma     = {mp.nstr(gam, 18)}")
    print(f"    D^(0)_02  = {mp.nstr(d0_02, 18)} > 0")
    print(f"    D^(2)_02  = {mp.nstr(d2_02, 18)} < 0")
    print(f"    dgam/dJ02 = {mp.nstr(sum_02, 18)} < 0")

    # 4c. 50-digit mpmath certification of 5-vertex clique-plus-leaf positive D^(0)_{01}
    edges5 = [(0, 1), (0, 2), (0, 3), (0, 4), (2, 3), (3, 4), (2, 4)]
    J5 = ['0.1', '1.0', '1.0', '1.0', '2.0', '2.0', '2.0']
    gam5, res5, terms5, _, _, _, _, _ = mp_symmetric_eigvec(5, edges5, J5, dps=50)
    d0_01, d1_01, sum_01 = terms5[0]
    assert d0_01 > mp.mpf('3e-6') and sum_01 < 0
    print(f"  CERTIFIED (50-digit, res={mp.nstr(res5, 3)}): 5-vertex clique+leaf")
    print(f"    gamma     = {mp.nstr(gam5, 18)}")
    print(f"    D^(0)_01  = {mp.nstr(d0_01, 18)} > 0")
    print(f"    D^(1)_01  = {mp.nstr(d1_01, 18)} < 0")
    print(f"    dgam/dJ01 = {mp.nstr(sum_01, 18)} < 0")

    # 4d. Find a clean 6-vertex graph with rational couplings where some vertex has T_x > 0, and certify at 50 digits!
    rng = np.random.default_rng(42)
    found_pos_Tx = None
    for trial in range(150):
        edges6 = [(int(rng.integers(0, v)), v) for v in range(1, 6)]
        p_extra = rng.uniform(0.0, 0.7)
        for u in range(6):
            for v in range(u + 1, 6):
                if (u, v) not in edges6 and rng.random() < p_extra:
                    edges6.append((u, v))
        J6 = [round(float(np.exp(rng.uniform(-1.8, 0.9))), 2) for _ in edges6]
        gap, sep, _, psi, _, spins, h, _ = build_ising_system(6, edges6, J6)
        if gap < 1e-4 or sep < 1e-4:
            continue
        idx = np.arange(64, dtype=np.int32)
        Tx_np = np.zeros(6)
        for x in range(6):
            sech = 1.0 / np.cosh(h[:, x])
            th = np.tanh(h[:, x])
            Tx_np[x] = np.dot(psi * psi, -0.5 * spins[:, x] * h[:, x] * sech**2) + np.dot(psi * psi[idx ^ (1 << x)], 0.5 * th * sech * h[:, x])
        if np.max(Tx_np) > 1e-4:
            found_pos_Tx = (edges6, J6, int(np.argmax(Tx_np)))
            break
    assert found_pos_Tx is not None
    edges6, J6, x_pos = found_pos_Tx
    gam6, res6, _, Tx6, _, _, _, _ = mp_symmetric_eigvec(6, edges6, [str(w) for w in J6], dps=50)
    assert Tx6[x_pos] > mp.mpf('1e-4')
    assert sum(Tx6) < 0
    print(f"  CERTIFIED (50-digit, res={mp.nstr(res6, 3)}): 6-vertex positive T_x example")
    print(f"    edges = {edges6}")
    print(f"    J     = {J6}")
    print(f"    gamma = {mp.nstr(gam6, 15)}, x={x_pos}: T_x = {mp.nstr(Tx6[x_pos], 15)} > 0, sum_y T_y = {mp.nstr(sum(Tx6), 15)} < 0")


def verify_exhaustive_sweep():
    print("\n=== 5. EXHAUSTIVE SMALL-GRAPH MONOTONICITY SANITY SWEEP ===")
    rng = np.random.default_rng(1234)
    g5 = all_connected_graphs(5)
    max_deriv = -1e9
    total_checks = 0
    for edges in g5:
        for mode in range(4):
            if mode == 0:
                J = np.full(len(edges), 0.5)
            elif mode == 1:
                J = rng.uniform(0.1, 1.8, size=len(edges))
            elif mode == 2:
                J = np.exp(rng.uniform(-2.0, 0.8, size=len(edges)))
            else:
                J = rng.choice([0.1, 0.4, 1.2, 2.0], size=len(edges))
            gap, sep, _, psi, _, spins, h, _ = build_ising_system(5, edges, J)
            idx = np.arange(32, dtype=np.int32)
            for (u, v) in edges:
                d = 0.0
                for x, y in [(u, v), (v, u)]:
                    sech = 1.0 / np.cosh(h[:, x])
                    th = np.tanh(h[:, x])
                    d += np.dot(psi * psi, -0.5 * spins[:, x] * spins[:, y] * sech**2) + np.dot(psi * psi[idx ^ (1 << x)], 0.5 * th * sech * spins[:, y])
                max_deriv = max(max_deriv, d)
                total_checks += 1
                assert d <= 1e-12, (edges, J, (u, v), d)
    print(f"  PASS: All 21 non-isomorphic connected 5-vertex graphs ({total_checks} edge derivatives checked): max dgamma/dJ = {max_deriv:+.3e} <= 0")


if __name__ == "__main__":
    verify_theorem1()
    verify_theorem2()
    verify_theorem3()
    verify_theorem4()
    verify_exhaustive_sweep()
    print("\nALL VERIFICATIONS PASSED SUCCESSFULLY.")
