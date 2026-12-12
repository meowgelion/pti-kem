"""Support-Minors at degree b = 3: alternating (PTI) vs generic instances, against the
estimator's expected-rank formula. Extends sm_b2.py; the real attack runs at b = 5..11."""
import itertools, sys
from math import comb
import numpy as np
sys.path.insert(0, "../python")
import pti
from attacks import sm_matrix


def sm_b(Ms, rows, nprime, r, q, b):
    """Multiply every b=1 equation by every monomial of degree b-1 in x."""
    A1, nT = sm_matrix(Ms, rows, nprime, r, q)
    K = len(Ms)
    monos = list(itertools.combinations_with_replacement(range(K), b))
    midx = {mo: t for t, mo in enumerate(monos)}
    mults = list(itertools.combinations_with_replacement(range(K), b - 1))
    out = np.zeros((A1.shape[0] * len(mults), len(monos) * nT), np.int64)
    for u, mu in enumerate(mults):
        for k in range(K):
            p = midx[tuple(sorted(mu + (k,)))]
            out[u * A1.shape[0]:(u + 1) * A1.shape[0], p * nT:(p + 1) * nT] += A1[:, k * nT:(k + 1) * nT]
    return out % q, len(monos) * nT


def expected(n, nprime, K, r, b):
    return sum((-1) ** (i + 1) * comb(nprime, r + i) * comb(n + i - 1, i) * comb(K + b - i - 1, b - i) for i in range(1, b + 1))


rng = np.random.default_rng(11)
q = 31
worse = 0
for (n, K, r, nprime) in [(6, 5, 2, 3), (7, 5, 2, 4), (6, 6, 2, 4), (8, 4, 2, 4), (7, 6, 2, 3), (9, 4, 4, 5)]:
    alts = [(lambda U: (U - U.T) % q)(rng.integers(0, q, (n, n))) for _ in range(K - 1)]
    X = rng.integers(0, q, (n, r)); E = pti.mm(pti.mm(X, pti.symplectic(r) % q, q), X.T, q)
    s = rng.integers(0, q, K - 1)
    Ca = (sum(int(s[k]) * alts[k] for k in range(K - 1)) + E) % q
    gens = [rng.integers(0, q, (n, n)) for _ in range(K - 1)]
    Eg = pti.mm(rng.integers(0, q, (n, r)), rng.integers(0, q, (r, n)), q)
    Cg = (sum(int(s[k]) * gens[k] for k in range(K - 1)) + Eg) % q
    Ma, dim = sm_b([Ca] + alts, n, nprime, r, q, 3)
    Mg, _ = sm_b([Cg] + gens, n, nprime, r, q, 3)
    ra, rg = pti.rank(Ma, q), pti.rank(Mg, q)
    e = expected(n, nprime, K, r, 3)
    worse += ra > rg
    print(f"b=3 n={n} K={K} r={r} n'={nprime}: unknowns {dim}, formula min(exp,dim-1)={min(e, dim - 1)}, "
          f"generic {rg}, alternating {ra} -> alternating {'<=' if ra <= rg else '> GENERIC'}", flush=True)
print("cases where alternating gave the attacker more equations:", worse)
