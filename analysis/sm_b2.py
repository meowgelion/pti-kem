"""Support-Minors at degree b = 2: rank of the system for alternating (PTI) vs generic instances,
against CryptographicEstimators' expected-rank formula. If alternating instances never give MORE
independent equations than generic ones, the generic Support-Minors estimates are not optimistic."""
import itertools, sys
from math import comb
import numpy as np
sys.path.insert(0, "../python")
import pti
from attacks import sm_matrix


def sm_b2(Ms, rows, nprime, r, q):
    A1, nT = sm_matrix(Ms, rows, nprime, r, q)          # columns (k, T): x_k c_T
    K = len(Ms)
    pairs = [(i, j) for i in range(K) for j in range(i, K)]
    pidx = {p: t for t, p in enumerate(pairs)}
    out = np.zeros((A1.shape[0] * K, len(pairs) * nT), np.int64)
    for l in range(K):                                   # multiply every b=1 equation by x_l
        for k in range(K):
            p = pidx[(min(k, l), max(k, l))]
            out[l * A1.shape[0]:(l + 1) * A1.shape[0], p * nT:(p + 1) * nT] += A1[:, k * nT:(k + 1) * nT]
    return out % q, len(pairs) * nT


def expected(n, nprime, K, r, b):
    e = sum((-1) ** (i + 1) * comb(nprime, r + i) * comb(n + i - 1, i) * comb(K + b - i - 1, b - i) for i in range(1, b + 1))
    return e, comb(nprime, r) * comb(K + b - 1, b)


rng = np.random.default_rng(7)
q = 31
for (n, K, r, nprime) in [(8, 6, 2, 4), (9, 7, 2, 4), (10, 6, 4, 6), (8, 8, 2, 4), (12, 5, 4, 6), (7, 9, 2, 4)]:
    alts = [(lambda U: (U - U.T) % q)(rng.integers(0, q, (n, n))) for _ in range(K - 1)]
    X = rng.integers(0, q, (n, r)); E = pti.mm(pti.mm(X, pti.symplectic(r) % q, q), X.T, q)
    s = rng.integers(0, q, K - 1)
    Ca = (sum(int(s[k]) * alts[k] for k in range(K - 1)) + E) % q
    gens = [rng.integers(0, q, (n, n)) for _ in range(K - 1)]
    Eg = pti.mm(rng.integers(0, q, (n, r)), rng.integers(0, q, (r, n)), q)
    Cg = (sum(int(s[k]) * gens[k] for k in range(K - 1)) + Eg) % q
    Ma, dim = sm_b2([Ca] + alts, n, nprime, r, q)
    Mg, _ = sm_b2([Cg] + gens, n, nprime, r, q)
    ra, rg = pti.rank(Ma, q), pti.rank(Mg, q)
    e, d2 = expected(n, nprime, K, r, 2)
    print(f"b=2 n={n} K={K} r={r} n'={nprime}: unknowns {dim}, formula min(exp,dim-1)={min(e, dim - 1)}, "
          f"generic {rg}, alternating {ra} -> alternating {'<=' if ra <= rg else '> GENERIC'}", flush=True)
