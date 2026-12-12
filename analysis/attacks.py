"""Real attacks on small PTI-KEM instances, to check the cost model against reality.

1. Support-Minors (b = 1) message recovery: the attack that sets the parameters. It must break toy
   instances exactly when the linearization condition in costs.py says it should.
2. Structure check: does the *alternating* structure make the Support-Minors system larger in rank
   than for a generic MinRank instance? If it did, the generic estimate would be too optimistic.
3. Pfaffian modeling (r = 2): rank <= 2 <=> all 4x4 principal Pfaffians vanish (degree 2).
"""
import itertools
import sys
import time
from math import comb

import numpy as np

sys.path.insert(0, "../python")
import pti  # noqa: E402
from pti import Params, rref, kernel  # noqa: E402


def sm_matrix(Ms, rows, nprime, r, q):
    """Support-Minors b=1 for sum_k x_k Ms[k] of rank <= r. Unknowns y[k,T] = x_k c_T, T in C([n'], r).
    For each row i and J in C([n'], r+1): sum_t (-1)^t M_{i,J_t}(x) c_{J - J_t} = 0."""
    K = len(Ms)
    Ts = list(itertools.combinations(range(nprime), r))
    tidx = {T: i for i, T in enumerate(Ts)}
    Js = list(itertools.combinations(range(nprime), r + 1))
    A = np.zeros((rows * len(Js), K * len(Ts)), np.int64)
    row = 0
    for i in range(rows):
        for J in Js:
            for t, j in enumerate(J):
                T = tidx[J[:t] + J[t + 1:]]
                sgn = 1 if t % 2 == 0 else q - 1
                for k in range(K):
                    A[row, k * len(Ts) + T] = sgn * Ms[k][i, j] % q
            row += 1
    return A % q, len(Ts)


def sm_attack(pk, ct, nprime):
    """Recover s from (pk, ct) alone. Homogeneous form: x_0 C + sum_k x_k A_k with x = (1, -s)."""
    P = pk.P
    q, n = P.q, P.n
    C = pti.from_sup(pti.unpack(ct, n * (n - 1) // 2, P), n) % q
    Ms = [C] + [pti.from_sup(pk.Asup[k], n) % q for k in range(P.m)]
    A, nT = sm_matrix(Ms, n, nprime, P.r, q)
    rk, N = kernel(A, q)
    if N.shape[1] != 1:
        return None, A.shape, rk
    y = N[:, 0].reshape(P.m + 1, nT)
    T = int(np.flatnonzero(y[0])[0])
    x = y[:, T] * pow(int(y[0, T]), q - 2, q) % q
    return (-x[1:]) % q, A.shape, rk


def expected_rank(n_rows, nprime, K, r):
    """CryptographicEstimators' expected rank for b = 1 (q > 2): min(dim - 1, n_rows * C(n', r+1))."""
    dim = K * comb(nprime, r)
    return min(dim - 1, n_rows * comb(nprime, r + 1)), dim


def demo_sm():
    print("== 1. Support-Minors message recovery on toy instances (no secret key used)")
    for (q, n, m, d, r) in [(31, 40, 8, 10, 4), (31, 48, 9, 12, 6), (13, 60, 11, 15, 6)]:
        P = Params(f"toy-{n}", q, n, m, d, r)
        pk, sk = pti.keygen(P, b"\x01" * 32)
        ct, K = pti.encaps(pk, b"\x02" * 32)
        s_true = pti.Xof(q, b"\x02" * 32, b"s").take(m)
        need = next(npr for npr in range(r + 1, n + 1) if n * comb(npr, r + 1) >= (m + 1) * comb(npr, r) - 1)
        t0 = time.perf_counter()
        s, shape, rk = sm_attack(pk, ct, need)
        ok = s is not None and np.array_equal(s, s_true)
        print(f"  q={q} n={n} m={m} r={r}: model says n'={need} suffices; system {shape[0]}x{shape[1]}, "
              f"rank {rk}; s recovered: {ok}  ({time.perf_counter() - t0:.1f}s)")
        if need > r + 1:
            s2, shape2, rk2 = sm_attack(pk, ct, need - 1)
            print(f"      with n'={need - 1} (below the model's threshold): system {shape2[0]}x{shape2[1]}, "
                  f"rank {rk2}, kernel dim {shape2[1] - rk2} -> {'recovered' if s2 is not None else 'fails, as predicted'}")


def demo_structure():
    print("== 2. Rank of the Support-Minors system: alternating (PTI) vs generic vs formula")
    rng = np.random.default_rng(1)
    for (q, n, K, r, nprime) in [(31, 14, 4, 4, 6), (31, 16, 5, 4, 6), (31, 12, 6, 2, 5), (31, 20, 4, 6, 8),
                                 (31, 10, 8, 4, 7), (31, 18, 3, 6, 8)]:
        # alternating instance with a planted rank-r solution, as in PTI-KEM
        alts = []
        for _ in range(K - 1):
            U = rng.integers(0, q, (n, n)); alts.append((U - U.T) % q)
        X = rng.integers(0, q, (n, r))
        E = pti.mm(pti.mm(X, pti.symplectic(r) % q, q), X.T, q)
        s = rng.integers(0, q, K - 1)
        Calt = (sum(int(s[k]) * alts[k] for k in range(K - 1)) + E) % q
        # generic instance with a planted rank-r solution
        gens = [rng.integers(0, q, (n, n)) for _ in range(K - 1)]
        Eg = pti.mm(rng.integers(0, q, (n, r)), rng.integers(0, q, (r, n)), q)
        Cg = (sum(int(s[k]) * gens[k] for k in range(K - 1)) + Eg) % q
        ra = pti.rank(sm_matrix([Calt] + alts, n, nprime, r, q)[0], q)
        rg = pti.rank(sm_matrix([Cg] + gens, n, nprime, r, q)[0], q)
        ex, dim = expected_rank(n, nprime, K, r)
        print(f"  n={n} K={K} r={r} n'={nprime}: unknowns {dim}, formula {ex}, generic {rg}, alternating {ra}"
              f"  -> alternating {'<=' if ra <= rg else '>'} generic")


def pfaffian4(M, a, b, c, d):
    return None  # placeholder (symbolic version below)


def demo_pfaffian():
    """r = 2: every 4x4 principal Pfaffian Pf = M_ab M_cd - M_ac M_bd + M_ad M_bc of M(s) = C - sum s_k A_k
    vanishes. Each is quadratic in s; linearize over monomials {1, s_i, s_i s_j}."""
    print("== 3. Pfaffian modeling (degree r/2 + 1 = 2) on an r = 2 toy instance")
    q, n, m = 31, 24, 6
    P = Params("pf", q, n, m, 6, 2)
    pk, sk = pti.keygen(P, b"\x03" * 32)
    ct, _ = pti.encaps(pk, b"\x04" * 32)
    s_true = pti.Xof(q, b"\x04" * 32, b"s").take(m)
    C = pti.from_sup(pti.unpack(ct, n * (n - 1) // 2, P), n) % q
    A = [pti.from_sup(pk.Asup[k], n) % q for k in range(m)]
    # entry (a,b) of M(s) as affine form: vector over [1, s_1..s_m]
    L = lambda a, b: np.array([C[a, b]] + [(-A[k][a, b]) % q for k in range(m)], np.int64)
    mons = [(i, j) for i in range(m + 1) for j in range(i, m + 1)]   # products of [1, s] entries
    midx = {mo: t for t, mo in enumerate(mons)}

    def prod(u, w):
        out = np.zeros(len(mons), np.int64)
        for i in range(m + 1):
            for j in range(m + 1):
                out[midx[(min(i, j), max(i, j))]] += u[i] * w[j]
        return out % q

    rows = []
    for (a, b, c, d) in itertools.combinations(range(n), 4):
        rows.append((prod(L(a, b), L(c, d)) - prod(L(a, c), L(b, d)) + prod(L(a, d), L(b, c))) % q)
        if len(rows) > 3 * len(mons):
            break
    R = np.array(rows)
    rk, N = kernel(R, q)
    ok = False
    if N.shape[1] == 1:
        y = N[:, 0] * pow(int(N[midx[(0, 0)], 0]), q - 2, q) % q
        s = np.array([y[midx[(0, k)]] for k in range(1, m + 1)])
        ok = np.array_equal(s, s_true)
    print(f"  q={q} n={n} m={m} r=2: {len(rows)} Pfaffians in {len(mons)} monomials, rank {rk}; s recovered: {ok}")


if __name__ == "__main__":
    demo_sm()
    demo_structure()
    demo_pfaffian()
