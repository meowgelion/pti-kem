"""Extended cryptanalysis of the named parameter sets.

Adds three attack families to costs.py and reports every attack, classical and quantum, per level:

1. Direct algebraic key recovery. The public blocks satisfy, for every form k and every pair of
   basis columns a < b of the secret O' (each column o_a in F_q^v):
       o_a^T P1_k o_b + o_a^T (P2_k)_b - (P2_k)_a^T o_b + (P3_k)_ab = 0.
   Using t columns gives M = m t(t-1)/2 quadratic equations in N = t v unknowns. We price the
   system as a semi-regular quadratic system (degree of regularity from the Hilbert series
   (1 - z^2)^M / (1 - z)^N), solved by linear algebra on the Macaulay matrix with exponent 2
   (attacker-favourable), optionally after guessing g unknowns (hybrid approach).
2. Wedge attack on the public key together with a ciphertext: (A_1..A_m, C) has a planted
   totally isotropic subspace of dimension d - r (the part of V on which the error vanishes).
3. Quantum costs: Grover halves the exponent of every exhaustive-guessing component.
   Algebraic linear-algebra steps get no known quantum speedup.
"""
from __future__ import annotations

import json
import sys
from functools import lru_cache
from math import comb, inf, log2

from costs import kernel, lb, pfaffian, support_minors, ti_sequential, wedge, enumerate_s


def hilbert_dreg(N, M, Dmax=400):
    """First degree D where the series (1 - z^2)^M / (1 - z)^N has a non-positive coefficient."""
    for D in range(1, Dmax + 1):
        c = 0
        for i in range(0, D // 2 + 1):
            c += (-1) ** i * comb(M, i) * comb(N + D - 2 * i - 1, D - 2 * i)
        if c <= 0:
            return D
    return None


def dreg_asymptotic(N, M):
    """Bardet-Faugere-Salvy: for M = alpha N quadratic equations (alpha > 1), the semi-regular
    degree of regularity is about (alpha - 1/2 - sqrt(alpha (alpha - 1))) N."""
    a = M / N
    return max(2, int((a - 0.5 - (a * (a - 1)) ** 0.5) * N))


def direct_key_recovery(q, n, m, d, max_t=None, max_guess=60):
    """min over t (columns used) and g (guessed unknowns) of g log q + 2 log2 C(N - g + D, D)."""
    v = n - d
    best = (inf, None)
    max_t = max_t or d
    for t in range(2, max_t + 1):
        M = m * t * (t - 1) // 2
        N = t * v
        if M < N // 4:          # far underdetermined: needs too many guesses, skip quickly
            continue
        for g in (range(0, max_guess + 1, 5) if t * v <= 400 else [0]):
            Ng = N - g
            if M < Ng:
                continue
            D = hilbert_dreg(Ng, M, Dmax=120) if Ng <= 400 else None
            if D is None:
                D = dreg_asymptotic(Ng, M)
            c = g * log2(q) + 2 * lb(comb(Ng + D, D))
            if c < best[0]:
                best = (c, dict(t=t, guessed=g, N=Ng, M=M, dreg=D))
    return best


def wedge_with_ciphertext(q, n, m, d, r):
    return wedge(q, n, m + 1, d - r)


def quantum(name_cost):
    """Grover on the guessing part. kernel/enumeration are pure guessing; hybrid algebraic
    attacks only halve their guessing component; pure linear algebra is unchanged."""
    out = {}
    for k, (c, p) in name_cost.items():
        if k in ("kernel", "enumerate_s", "ti_recovery"):
            out[k] = c / 2
        elif k == "support_minors" and p and p.get("lv"):
            out[k] = c - p["lv"] * log2(31) / 2
        elif k == "direct_key_recovery" and p and p.get("guessed"):
            out[k] = c - p["guessed"] * log2(31) / 2
        else:
            out[k] = c
    return out


def analyse(name, q, n, m, d, r, lam):
    a = {
        "support_minors": support_minors(q, n, m + 1, r),
        "pfaffian": pfaffian(q, m, r),
        "kernel": kernel(q, n, m, r),
        "enumerate_s": enumerate_s(q, m),
        "wedge": wedge(q, n, m, d),
        "wedge_with_ciphertext": wedge_with_ciphertext(q, n, m, d, r),
        "direct_key_recovery": direct_key_recovery(q, n, m, d),
        "ti_recovery": ti_sequential(q, n, m, d),
    }
    classical = {k: round(v[0], 1) for k, v in a.items()}
    qcost = {k: round(v, 1) for k, v in quantum(a).items()}
    return dict(name=name, q=q, n=n, m=m, d=d, r=r, lam=lam,
                classical=classical, quantum=qcost,
                params={k: v[1] for k, v in a.items()},
                min_classical=min(classical.values()), min_quantum=min(qcost.values()))


SETS = {"pti-128": (31, 496, 56, 142, 116, 128),
        "pti-192": (31, 872, 90, 250, 212, 192),
        "pti-256": (31, 1248, 122, 357, 306, 256)}

if __name__ == "__main__":
    names = sys.argv[1:] or list(SETS)
    for nm in names:
        res = analyse(nm, *SETS[nm])
        print(json.dumps(res, default=str), flush=True)
        json.dump(res, open(f"/tmp/cryptanalysis_{nm}.json", "w"), indent=1, default=str)
