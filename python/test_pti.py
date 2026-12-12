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
        assert P.d == math.ceil(P.n / 3.5)                  # d = ceil(n / C), C = 3.5 >= 3
        assert 3 * P.d < P.n                                # below the n/3 attack threshold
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


def _reject_key(sk, ct):
    return pti.H(b"PTI-reject", sk.z, pti.H(ct))


def _ct_from(P, C):
    return pti.pack(C[pti.sup(P.n)] % P.q, P.bits)


def _alt_rank(P, rank_, seed):
    X = pti.Xof(P.q, seed, b"X").take(P.n * rank_).reshape(P.n, rank_)
    return mm(mm(X, pti.symplectic(rank_) % P.q, P.q), X.T, P.q)


@pytest.mark.parametrize("name", ["pti-toy", "pti-128"])
def test_edge_case_ciphertexts_are_rejected(name):
    P = PARAMS[name]
    pk, sk = pti.keygen(P)
    T = P.n * (P.n - 1) // 2
    s = pti.Xof(P.q, b"e" * 32, b"s").take(P.m)
    base = pti.from_sup(s.astype(np.int64) @ pk.Asup.astype(np.int64) % P.q, P.n)
    cases = {
        "zero": np.zeros((P.n, P.n), np.int64),
        "no error": base,
        "error rank r-2": base + _alt_rank(P, P.r - 2, b"a" * 32),
        "error rank r+2": base + _alt_rank(P, P.r + 2, b"b" * 32),
    }
    for label, C in cases.items():
        ct = _ct_from(P, C % P.q)
        assert len(ct) == P.ct_bytes
        assert pti.decaps(sk, ct) == _reject_key(sk, ct), label


def test_decaps_deterministic_and_encaps_randomized():
    P = PARAMS["pti-toy"]
    pk, sk = pti.keygen(P)
    ct1, K1 = pti.encaps(pk)
    ct2, K2 = pti.encaps(pk)
    assert ct1 != ct2 and K1 != K2
    assert pti.decaps(sk, ct1) == pti.decaps(sk, ct1) == K1


def test_many_round_trips_level1():
    P = PARAMS["pti-128"]
    pk, sk = pti.keygen(P)
    for _ in range(20):
        ct, K = pti.encaps(pk)
        assert pti.decaps(sk, ct) == K
