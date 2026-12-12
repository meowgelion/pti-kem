"""Attack-cost model for PTI-KEM (alternating planted-TI KEM). All costs are log2 of bit operations
(roughly: field operations, no memory cost). Every model here is a *known* attack or a direct
adaptation; the minimum over all of them is the claimed security. This is an estimate, not a proof.

Instance seen by the attacker: m alternating n x n forms A_k over F_q with a planted d-dim TI space V,
and a ciphertext C = sum s_k A_k + E with E alternating of rank r (even).
"""
from __future__ import annotations

from functools import lru_cache
from math import comb, log2, ceil, inf


def lb(x: float) -> float:
    return log2(x) if x > 0 else -inf


# ---------------------------------------------------------------- MinRank on the ciphertext
def support_minors(q, n, K, r, max_b=30):
    """Support-Minors (Bardet et al. 2020) with Block-Wiedemann, as in CryptographicEstimators
    (dimension / expected-rank formulas copied from its MREstimator), hybridized by guessing `lv`
    coefficients of s. K = number of matrices including C (homogeneous form: K = m + 1).
    Rows = n (all rows of C), columns n' <= n chosen freely."""
    best = (inf, None)
    for lv in range(0, K - 1):
        Kr = K - lv
        for b in range(1, max_b + 1):
            for npr in range(r + b, n + 1):
                dim = comb(npr, r) * comb(Kr + b - 1, b)
                exp = sum((-1) ** (i + 1) * comb(npr, r + i) * comb(n + i - 1, i) * comb(Kr + b - i - 1, b - i)
                          for i in range(1, b + 1))
                if exp >= dim - 1:
                    # Block Wiedemann: 3 * row_density * ncols^2, row density K(r+1)
                    t = lb(3 * Kr * (r + 1)) + 2 * lb(dim) + lv * log2(q)
                    if t < best[0]:
                        best = (t, dict(lv=lv, b=b, nprime=npr))
                    break  # smallest valid n' is optimal for this (lv, b)
        if lv * log2(q) > best[0]:
            break
    return best


def pfaffian(q, m, r):
    """Pfaffian modeling: rank(C - sum s_k A_k) <= r  <=>  all principal Pfaffians of order r+2 vanish.
    These have degree h = r/2 + 1 in s. Linearize at degree h (monomials C(m'+h, h)), Wiedemann cost
    N^2 * (row weight ~ N^(1/2) upper bound ignored: we use N^2, i.e. favourable to the attacker),
    hybridized by guessing coefficients."""
    h = r // 2 + 1
    best = (inf, None)
    for lv in range(0, m):
        N = comb(m - lv + h, h)
        t = 2 * lb(N) + lv * log2(q)
        if t < best[0]:
            best = (t, dict(lv=lv))
    return best


def kernel(q, n, m, r):
    """Kernel search, improved: a random u-dim subspace U meets ker(E) (dim n-r) with probability
    ~q^-(r-u+1); given that, (C - sum s_k A_k) U z = 0 is linear in (z, s (x) z) with u(m+1) unknowns
    and n equations, solvable when u(m+1) <= n + 1."""
    u = max(1, (n + 1) // (m + 1))
    u = min(u, r)
    return (r - u + 1) * log2(q) + 3 * log2(n), dict(u=u)


def enumerate_s(q, m):
    return m * log2(q) + 2 * log2(m), {}


# ---------------------------------------------------------------- key recovery (planted TI)
def ti_sequential(q, n, m, d):
    """LQTZ-style recovery: find S <= V of dim k with mk >= n - d, then V = S^perp. Guess vectors of V
    one at a time inside the running orthogonal complement: step j succeeds w.p. q^-(n - j*m - d)."""
    e = sum(max(0, n - j * m - d) for j in range(0, n))
    return e * log2(q) + 3 * log2(n), {}


def generic_ti_dims(n, m):
    """Largest k for which a random alternating m-tuple has k-dim TI subspaces (expected count >= 1):
    k(n-k) - m k(k-1)/2 >= 0."""
    k = 1
    while (k + 1) * (n - k - 1) - m * (k + 1) * k / 2 >= 0:
        k += 1
    return k


# ---------------------------------------------------------------- full report
def report(q, n, m, d, r, lam):
    bits = q.bit_length()
    out = {}
    out["support_minors"] = support_minors(q, n, m + 1, r)
    out["pfaffian"] = pfaffian(q, m, r)
    out["kernel"] = kernel(q, n, m, r)
    out["enumerate_s"] = enumerate_s(q, m)
    out["ti_recovery"] = ti_sequential(q, n, m, d)
    out["wedge"] = wedge(q, n, m, d)
    sec = min(v[0] for v in out.values())
    checks = {
        "r even, 0 < r < d": r % 2 == 0 and 0 < r < d,
        "d < n/3 (intersection/KS-type attacks need d >= n/3)": 3 * d < n,
        "no generic TI subspace of dim r+1": generic_ti_dims(n, m) < r + 1,
        "planted V unique (d >= 3 log2 n)": d >= 3 * log2(n),
        "m <= n - d (rank-defect)": m <= n - d,
        "decaps system overdetermined": (n - d) * (d - r) >= m + 64,
    }
    fail = -(d - r + 1) * log2(q)
    return dict(security=sec, attacks=out, checks=checks, fail_log2=fail,
                ct_bytes=(n * (n - 1) // 2 * bits + 7) // 8,
                pk_bytes=32 + (m * d * (d - 1) // 2 * bits + 7) // 8,
                ok=all(checks.values()) and sec >= lam and fail <= -lam and m * log2(q) >= lam)


def wedge(q, n, m, d):
    """Ran's wedge attack (Eurocrypt 2026; odd-characteristic analogues by Jin et al. and Merz-Ran).
    Each public form lies in Ann(V) ∧ F^n, so A_k ∧ ω = 0 where ω ∈ Λ^v is the Plücker vector of the
    (n-d)-dim annihilator. Restrict to a random subspace W of dim v + d' (it meets V in dim d' for
    free): unknowns C(v+d', v), equations m * C(v+d', v+2) = m * C(v+d', d'-2). Linearize when the
    equations suffice; sparse solve ~ 2 log2(unknowns) + log2(row weight)."""
    v = n - d
    best = (inf, None)
    for dp in range(2, d + 1):
        U = comb(v + dp, dp)
        if m * comb(v + dp, dp - 2) >= U - 1:
            t = 2 * lb(U) + lb(m * (v + 2))
            return (t, dict(dprime=dp))
    return best
