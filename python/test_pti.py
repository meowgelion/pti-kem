"""Tests for PTI-KEM. Default: toy + level 1. `pytest -m slow` adds levels 3 and 5."""
import math

import numpy as np
import pytest

import pti
from pti import PARAMS, mm, rank

SLOW = {"pti-192", "pti-256"}


def sets():
    return [pytest.param(k, marks=pytest.mark.slow) if k in SLOW else k
            for k in ["pti-toy", "pti-128", "pti-192", "pti-256"]]


def basis(sk):
    return np.vstack([sk.Op, np.eye(sk.P.d, dtype=np.int64)])


def test_parameters_are_in_lqtz_regime():
    for name in ["pti-128", "pti-192", "pti-256"]:
        P = PARAMS[name]
        assert P.m == math.ceil(P.n / math.log2(P.n))      # m = ceil(n / log n)
        assert P.d == math.ceil(P.n / 4)                    # d = ceil(n / C), C = 4 >= 3
        assert P.r % 2 == 0 and P.r < P.d


@pytest.mark.parametrize("name", sets())
def test_public_forms_alternating_and_planted(name):
    P = PARAMS[name]
    pk, sk = pti.keygen(P)
    B = basis(sk)
    ks = range(P.m) if P.n <= 600 else range(0, P.m, 16)
    for k in ks:
        A = pti.from_sup(pk.Asup[k], P.n) % P.q
        assert not ((A + A.T) % P.q).any() and not np.diag(A).any()      # alternating
        assert not mm(mm(B.T, A, P.q), B, P.q).any()                      # V is totally isotropic


@pytest.mark.parametrize("name", sets())
def test_core_identity_and_round_trip(name):
    P = PARAMS[name]
    pk, sk = pti.keygen(P)
    _, sk2 = pti.keygen(P)
    pk2 = pti.load_pk(P, pk.data)
    assert np.array_equal(pk2.Asup, pk.Asup) and len(pk.data) == P.pk_bytes
    ct, K = pti.encaps(pk2)
    assert len(ct) == P.ct_bytes
    C = pti.from_sup(pti.unpack(ct, P.n * (P.n - 1) // 2, P), P.n) % P.q
    B = basis(sk)
    R = mm(mm(B.T, C, P.q), B, P.q)                 # B^T C B = B^T E B
    assert rank(R, P.q) == P.r
    assert pti.decaps(sk, ct) == K
    assert pti.decaps(sk, pti.tamper(P, ct)) != K
    assert pti.decaps(sk2, ct) != K


def test_recovers_exact_s():
    P = PARAMS["pti-128"]
    pk, sk = pti.keygen(P)
    s = pti.Xof(P.q, b"t" * 32, b"s").take(P.m)
    C = pti.from_sup(pti._encrypt_sup(pk, s), P.n) % P.q
    assert np.array_equal(pti.recover_s(sk, C), s)


def test_rejects_random_and_wrong_error():
    P = PARAMS["pti-toy"]
    pk, sk = pti.keygen(P)
    T = P.n * (P.n - 1) // 2
    rnd = pti.pack(pti.Xof(P.q, b"r" * 32, b"x").take(T), P.bits)
    assert pti.decaps(sk, rnd) == pti.H(b"PTI-reject", sk.z, pti.H(rnd))
    s = pti.Xof(P.q, b"s" * 32, b"s").take(P.m)
    E = pti.error_matrix(P, pti.Xof(P.q, b"e" * 32, b"E"))      # valid-looking error, wrong seed
    C = (pti.from_sup(s @ pk.Asup % P.q, P.n) + E) % P.q
    ct = pti.pack(C[pti.sup(P.n)], P.bits)
    assert pti.decaps(sk, ct) == pti.H(b"PTI-reject", sk.z, pti.H(ct))


def test_malformed():
    P = PARAMS["pti-toy"]
    pk, sk = pti.keygen(P)
    ct, _ = pti.encaps(pk)
    with pytest.raises(ValueError):
        pti.decaps(sk, ct[:-1])
    bad = bytearray(ct); bad[0] |= 0x1F
    with pytest.raises(ValueError):
        pti.decaps(sk, bytes(bad))


def test_failure_rate_matches_formula():
    P = PARAMS["pti-failtest"]
    delta = P.failure_probability()
    pk, sk = pti.keygen(P, b"\x05" * 32)
    trials = 2000
    fails = sum(pti.decaps(sk, ct) != K for ct, K in (pti.encaps(pk) for _ in range(trials)))
    sd = math.sqrt(trials * delta * (1 - delta))
    assert abs(fails - trials * delta) < 5 * sd + 3, (fails, trials * delta)


def test_failure_bounds_of_named_sets():
    for name in ["pti-128", "pti-192", "pti-256"]:
        P = PARAMS[name]
        lam = {"pti-128": 128, "pti-192": 192, "pti-256": 256}[name]
        assert -(P.d - P.r + 1) * math.log2(P.q) <= -lam
