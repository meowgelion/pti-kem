"""PTI-KEM: a key-encapsulation mechanism whose secret key is a planted totally-isotropic (TI)
subspace of a random alternating bilinear map (the planted model AT(n, m, q, d) of
Liu-Qiao-Tang-Zhang, arXiv:2609.31256).

RESEARCH CODE. Unreviewed, not constant-time. Use ML-KEM (FIPS 203) for real data.

Public key:  m alternating n x n matrices A_k that all vanish on a hidden d-dim subspace V.
Ciphertext:  C = sum_k s_k A_k + E,  E = X J X^T alternating of rank r.
Decryption:  restricting C to V kills every A_k and leaves E|_V of rank r; its kernel kills the
             error in the mixed block too, which leaves a linear system for s.  (../lean, ../spec.md)
"""
from __future__ import annotations

import hashlib
import math
import secrets
import sys
from dataclasses import dataclass

import numpy as np

BLOCK = 1024


@dataclass(frozen=True)
class Params:
    name: str
    q: int
    n: int
    m: int
    d: int
    r: int

    @property
    def v(self): return self.n - self.d

    @property
    def bits(self): return self.q.bit_length()

    @property
    def pk_bytes(self): return 32 + (self.m * self.d * (self.d - 1) // 2 * self.bits + 7) // 8

    @property
    def ct_bytes(self): return (self.n * (self.n - 1) // 2 * self.bits + 7) // 8

    def failure_probability(self) -> float:
        """Pr[the oil rows Z_o (d x r, uniform) are rank-deficient] (SPEC §5)."""
        # log1p / expm1 keep precision when every term is tiny (1 - prod would round to 0)
        return -math.expm1(sum(math.log1p(-float(self.q) ** (i - self.d)) for i in range(self.r)))


def lqtz(name, q, n, C=3.5, r=None, lam=None):
    """Parameters in the LQTZ regime: m = ceil(n / log2 n), d = ceil(n / C)."""
    m, d = math.ceil(n / math.log2(n)), math.ceil(n / C)
    return Params(name, q, n, m, d, r)


PARAMS = {P.name: P for P in [
    Params("pti-toy", 31, 40, 8, 10, 4),            # insecure, for tests and attack demos
    Params("pti-failtest", 5, 24, 5, 6, 4),         # insecure, failures are common
    lqtz("pti-128", 31, 496, C=3.5, r=116),        # m=56  d=142   best attack 2^129.9
    lqtz("pti-192", 31, 872, C=3.5, r=212),        # m=90  d=250   best attack 2^197.7
    lqtz("pti-256", 31, 1248, C=3.5, r=306),       # m=122 d=357   best attack 2^259.0
]}


# ---------------------------------------------------------------- hashing / XOF / packing
def H(*parts: bytes) -> bytes:
    h = hashlib.sha3_256()
    for x in parts:
        h.update(len(x).to_bytes(8, "little")); h.update(x)
    return h.digest()


class Xof:
    """Uniform F_q elements: SHAKE-256(H("PTI-xof", seed, dom) || LE64(j)) in 1024-byte blocks,
    little-endian 32-bit words masked to bitlength(q) bits, rejection of values >= q."""

    def __init__(self, q: int, seed: bytes, dom: bytes):
        self.q, self.mask = q, (1 << q.bit_length()) - 1
        self.pre = H(b"PTI-xof", seed, dom)
        self.j, self.buf = 0, np.zeros(0, np.int64)

    def _more(self, need):
        words = int(need * (self.mask + 1) / self.q * 1.05) + 64
        nb = max(1, -(-words // (BLOCK // 4)))
        data = b"".join(hashlib.shake_256(self.pre + j.to_bytes(8, "little")).digest(BLOCK)
                        for j in range(self.j, self.j + nb))
        self.j += nb
        w = np.frombuffer(data, "<u4").astype(np.int64) & self.mask
        self.buf = np.concatenate([self.buf, w[w < self.q]])

    def take(self, k):
        while self.buf.size < k:
            self._more(k - self.buf.size)
        out, self.buf = self.buf[:k], self.buf[k:]
        return out


def pack(vals, bits):
    v = np.asarray(vals, np.uint64).ravel()
    b = ((v[:, None] >> np.arange(bits, dtype=np.uint64)) & np.uint64(1)).astype(np.uint8)
    return np.packbits(b.ravel(), bitorder="little").tobytes()


def unpack(data, count, P: Params):
    bits = P.bits
    if len(data) != (count * bits + 7) // 8:
        raise ValueError("wrong length")
    b = np.unpackbits(np.frombuffer(data, np.uint8), bitorder="little")
    if b[count * bits:].any():
        raise ValueError("nonzero padding")
    x = (b[:count * bits].reshape(count, bits).astype(np.int64) << np.arange(bits)).sum(1)
    if (x >= P.q).any():
        raise ValueError("element >= q")
    return x


def sup(k):
    """Strict upper triangle indices (i < j), row by row."""
    return np.triu_indices(k, 1)


def from_sup(t, k):
    """Alternating k x k matrix from its strict upper triangle."""
    A = np.zeros((k, k), np.int64)
    A[sup(k)] = t
    return A - A.T


# ---------------------------------------------------------------- GF(q) linear algebra
def mm(A, B, q):
    """Exact product mod q via float64 BLAS (inner * (q-1)^2 < 2^53 for every set)."""
    return np.rint(np.asarray(A, np.float64) @ np.asarray(B, np.float64)).astype(np.int64) % q


def rref(M, q):
    M = np.array(M, np.int64) % q
    rows, cols = M.shape
    piv, r = [], 0
    for c in range(cols):
        if r == rows:
            break
        nz = np.flatnonzero(M[r:, c])
        if nz.size == 0:
            continue
        i = r + nz[0]
        if i != r:
            M[[r, i]] = M[[i, r]]
        M[r] = M[r] * pow(int(M[r, c]), q - 2, q) % q
        f = M[:, c].copy(); f[r] = 0
        nzr = np.flatnonzero(f)
        if nzr.size:
            M[nzr] = (M[nzr] - np.outer(f[nzr], M[r])) % q
        piv.append(c); r += 1
    return M, piv


def rank(M, q):
    return len(rref(M, q)[1])


def kernel(M, q):
    R, piv = rref(M, q)
    cols = M.shape[1]
    ps = set(piv)
    free = [c for c in range(cols) if c not in ps]
    N = np.zeros((cols, len(free)), np.int64)
    for j, f in enumerate(free):
        N[f, j] = 1
        for i, c in enumerate(piv):
            N[c, j] = (-R[i, f]) % q
    return len(piv), N


def solve_unique(A, b, q):
    m = A.shape[1]
    R, piv = rref(np.hstack([A, b[:, None]]), q)
    if m in piv or len(piv) != m:
        return None
    return R[:m, m].copy()


def symplectic(r):
    J = np.zeros((r, r), np.int64)
    h = r // 2
    J[:h, h:] = np.eye(h, dtype=np.int64)
    J[h:, :h] = -np.eye(h, dtype=np.int64)
    return J


# ---------------------------------------------------------------- keys
@dataclass
class PublicKey:
    P: Params
    data: bytes
    hpk: bytes
    Asup: np.ndarray   # (m, n(n-1)/2) strict upper triangles of the public forms


@dataclass
class SecretKey:
    P: Params
    seed: bytes
    z: bytes
    Op: np.ndarray     # v x d ;  V = colspan [O'; I_d]
    F: np.ndarray      # (m, v, d) ;  F_k = P1_k O' + P2_k
    pk: PublicKey


def _p1p2(P: Params, seed_pk):
    """Yield (P1_k, P2_k) for k = 0..m-1. P1 and P2 each come from ONE stream, consumed in order."""
    v, d, q = P.v, P.d, P.q
    x1, x2 = Xof(q, seed_pk, b"P1"), Xof(q, seed_pk, b"P2")
    iu = sup(v)
    for _ in range(P.m):
        P1 = np.zeros((v, v), np.int64)
        P1[iu] = x1.take(v * (v - 1) // 2)
        yield (P1 - P1.T) % q, x2.take(v * d).reshape(v, d)


def _assemble(P: Params, P1, P2, P3):
    v, n, q = P.v, P.n, P.q
    full = np.zeros((n, n), np.int16)
    full[:v, :v] = P1
    full[:v, v:] = P2
    full[v:, :v] = (-P2.T) % q
    full[v:, v:] = P3
    return full[sup(n)].astype(np.uint8 if q < 256 else np.int16)


def keygen(P: Params, seed: bytes | None = None):
    seed = secrets.token_bytes(32) if seed is None else seed
    x = hashlib.shake_256(H(b"PTI-sk", P.name.encode(), seed)).digest(96)
    seed_pk, seed_O, z = x[:32], x[32:64], x[64:]
    q, v, d = P.q, P.v, P.d
    Op = Xof(q, seed_O, b"O").take(v * d).reshape(v, d)
    F, Asup, P3s = [], [], []
    iu = sup(d)
    for P1, P2 in _p1p2(P, seed_pk):
        Fk = (mm(P1, Op, q) + P2) % q
        P3 = (-(mm(Op.T, Fk, q) - mm(P2.T, Op, q))) % q        # alternating, forced by isotropy
        F.append(Fk.astype(np.int16)); Asup.append(_assemble(P, P1, P2, P3)); P3s.append(P3[iu])
    data = seed_pk + pack(np.concatenate(P3s), P.bits)
    pk = PublicKey(P, data, H(b"PTI-pk", data), np.stack(Asup))
    return pk, SecretKey(P, seed, z, Op, np.stack(F), pk)


def load_pk(P: Params, data: bytes) -> PublicKey:
    if len(data) != P.pk_bytes:
        raise ValueError("wrong public key length")
    t = unpack(data[32:], P.m * P.d * (P.d - 1) // 2, P).reshape(P.m, -1)
    Asup = [_assemble(P, P1, P2, from_sup(t[k], P.d) % P.q) for k, (P1, P2) in enumerate(_p1p2(P, data[:32]))]
    return PublicKey(P, data, H(b"PTI-pk", data), np.stack(Asup))


# ---------------------------------------------------------------- KEM
def error_matrix(P: Params, G: Xof):
    while True:
        X = G.take(P.n * P.r).reshape(P.n, P.r)
        if rank(X, P.q) == P.r:
            return mm(mm(X, symplectic(P.r) % P.q, P.q), X.T, P.q)


def _encrypt_sup(pk: PublicKey, s):
    P = pk.P
    G = Xof(P.q, pk.hpk + pack(s, P.bits), b"G")
    E = error_matrix(P, G)
    iu = sup(P.n)
    acc = E[iu].astype(np.int64)
    for k in range(P.m):                       # sum_k s_k A_k, one form at a time
        acc += int(s[k]) * pk.Asup[k].astype(np.int64)
    return acc % P.q


def _key(pk, s, ct):
    return H(b"PTI-key", pk.hpk, pack(s, pk.P.bits), H(ct))


def encaps(pk: PublicKey, coins: bytes | None = None):
    coins = secrets.token_bytes(32) if coins is None else coins
    s = Xof(pk.P.q, coins, b"s").take(pk.P.m)
    ct = pack(_encrypt_sup(pk, s), pk.P.bits)
    return ct, _key(pk, s, ct)


def recover_s(sk: SecretKey, C):
    """SPEC §4 steps 2-4 on a full alternating n x n matrix C."""
    P = sk.P
    q, v, d, m, r = P.q, P.v, P.d, P.m, P.r
    Op = sk.Op
    Cvv, Cvo, Cov, Coo = C[:v, :v], C[:v, v:], C[v:, :v], C[v:, v:]
    Cvo2 = (mm(Cvv, Op, q) + Cvo) % q                              # (M^T C M)_vo
    Coo2 = (mm(Op.T, Cvo2, q) + mm(Cov, Op, q) + Coo) % q           # (M^T C M)_oo
    rk, N = kernel(Coo2, q)
    if rk != r:
        return None
    A = np.stack([mm(sk.F[k], N, q).ravel() for k in range(m)], axis=1)
    b = mm(Cvo2, N, q).ravel()
    k = min(m + 64, A.shape[0])
    if rank(A[:k], q) < m:
        k = A.shape[0]
    return solve_unique(A[:k], b[:k], q)


def decaps(sk: SecretKey, ct: bytes) -> bytes:
    P = sk.P
    C = from_sup(unpack(ct, P.n * (P.n - 1) // 2, P), P.n) % P.q
    s = recover_s(sk, C)
    if s is not None and pack(_encrypt_sup(sk.pk, s), P.bits) == ct:
        return _key(sk.pk, s, ct)
    return H(b"PTI-reject", sk.z, H(ct))


# ---------------------------------------------------------------- KAT / CLI
def kat_seed(tag, i):
    return hashlib.shake_256(tag + bytes([i])).digest(32)


def tamper(P, ct):
    t = unpack(ct, P.n * (P.n - 1) // 2, P)
    t[0] = (t[0] + 1) % P.q
    return pack(t, P.bits)


def kat_line(P, i):
    pk, sk = keygen(P, kat_seed(b"PTI-KAT-seed", i))
    _, sk2 = keygen(P, kat_seed(b"PTI-KAT-seed", i + 100))
    ct, K = encaps(load_pk(P, pk.data), kat_seed(b"PTI-KAT-coins", i))
    sha = lambda b: hashlib.sha3_256(b).hexdigest()
    return " ".join([P.name, str(i), sha(pk.data), sha(ct), K.hex(), decaps(sk, ct).hex(),
                     decaps(sk, tamper(P, ct)).hex(), decaps(sk2, ct).hex()])


def main(argv):
    if argv[:1] == ["kat"]:
        P = PARAMS[argv[1]]
        for i in range(int(argv[2]) if len(argv) > 2 else 2):
            print(kat_line(P, i), flush=True)
    elif argv[:1] == ["bench"]:
        import time
        P = PARAMS[argv[1]]
        t = [time.perf_counter()]
        pk, sk = keygen(P); t.append(time.perf_counter())
        pk2 = load_pk(P, pk.data); t.append(time.perf_counter())
        ct, K = encaps(pk2); t.append(time.perf_counter())
        ok = decaps(sk, ct) == K; t.append(time.perf_counter())
        ms = [1e3 * (b - a) for a, b in zip(t, t[1:])]
        print(f"python {P.name}: keygen {ms[0]:.0f} ms, load_pk {ms[1]:.0f} ms, encaps {ms[2]:.0f} ms, "
              f"decaps {ms[3]:.0f} ms, {'ok' if ok else 'MISMATCH'} | pk {P.pk_bytes} B, ct {P.ct_bytes} B")
    else:
        print("usage: pti.py kat <set> [count] | bench <set>", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
