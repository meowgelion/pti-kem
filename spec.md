# pti-kem specification (v0.1)

This document pins down every byte of pti-kem, so that another implementation can reproduce the known-answer vectors in `kat/kat.txt` exactly. For the background and the security argument, see `readme.md`.

The public key is drawn from the planted model `AT(n, m, q, d)` of Liu, Qiao, Tang and Zhang (arXiv:2609.31256).

Research code. Not for protecting real data.

## 1. Parameters

| set | q | n | m | d | r | v = n - d | public key | ciphertext | failure rate |
|---|---|---|---|---|---|---|---|---|---|
| pti-toy (insecure) | 31 | 40 | 8 | 10 | 4 | 30 | 257 B | 488 B | 2^-34 |
| pti-failtest (insecure) | 5 | 24 | 5 | 6 | 4 | 18 | | | about 2^-7 |
| pti-128 | 31 | 496 | 56 | 142 | 116 | 354 | 350,417 B | 76,725 B | 2^-133.8 |
| pti-192 | 31 | 872 | 90 | 250 | 212 | 622 | 1,750,814 B | 237,348 B | 2^-193.2 |
| pti-256 | 31 | 1248 | 122 | 357 | 306 | 891 | 4,845,415 B | 486,330 B | 2^-257.6 |

For the three named sets, `m = ⌈n / log₂ n⌉` and `d = ⌈n / 3.5⌉`. The error rank `r` is even, because alternating matrices always have even rank. The secret key is 32 bytes. Attack costs for each set are in `analysis/final_params.json`, and the analysis behind them is in `analysis/cryptanalysis.md`.

## 2. Building blocks

**Hash.** `H(x_1, ..., x_k) = SHA3-256(LE64(len x_1) || x_1 || ... || LE64(len x_k) || x_k)`, where `LE64` is an 8-byte little-endian length. Strings are hashed as their ASCII bytes, and the parameter set name (for example `pti-128`) is used as a string.

**Field elements from a seed.** `XOF(seed, dom)` produces a stream of elements of `F_q`:

1. Let `pre = H("PTI-xof", seed, dom)`.
2. The byte stream is block 0, block 1, block 2, and so on, where block `j` is the first 1024 bytes of `SHAKE-256(pre || LE64(j))`.
3. Read the stream as little-endian 32-bit words. Mask each word to `bitlength(q)` bits. Keep the value if it is less than `q`, otherwise skip it.

`take(k)` returns the next `k` kept values.

**Alternating matrices** are sampled as their strict upper triangle (`i < j`), row by row. The rest follows from `A[j][i] = -A[i][j]` and `A[i][i] = 0`. `sup(A)` means that strict upper triangle in the same order.

**Packing.** `pack` writes each element in `bitlength(q)` bits, little-endian, and pads the last byte with zeros. `unpack` rejects input of the wrong length, nonzero padding bits, or any element that is `q` or more.

**Symplectic matrix.** `J = [[0, I], [-I, 0]]`, of size `r × r`.

## 3. Key generation

```
seed                      32 random bytes (this is the secret key)
(seed_pk, seed_O, z)      first 96 bytes of SHAKE-256(H("PTI-sk", name, seed)), split into three 32-byte parts

O'  = XOF(seed_O, "O").take(v·d), read as a v × d matrix, row by row
V   = column span of [O'; I_d]

for k = 0 .. m-1:
    P1_k = next alternating v × v matrix from XOF(seed_pk, "P1")     (one stream for all k)
    P2_k = next v × d matrix from XOF(seed_pk, "P2")                 (one stream for all k)
    F_k  = P1_k O' + P2_k                                            (kept secret)
    P3_k = -(O'ᵀ F_k - P2_kᵀ O')                                     (alternating, forced)
    A_k  = [[P1_k, P2_k], [-P2_kᵀ, P3_k]]

pk  = seed_pk || pack(sup(P3_0) || ... || sup(P3_{m-1}))
hpk = H("PTI-pk", pk)
```

Every `A_k` is alternating, and `[O'; I]ᵀ A_k [O'; I] = 0`, so `V` is totally isotropic for all of them. Once `V` is fixed, `P1_k` and `P2_k` are uniform and `P3_k` is determined, so the tuple `(A_k)` is uniform among alternating tuples that vanish on `V`.

One difference from the planted model: `V` is drawn only from subspaces that meet `span(e_1 ... e_v)` in zero. This changes the distribution by at most `1/(q-1)` in statistical distance.

## 4. Encapsulation

```
s  = XOF(coins, "s").take(m)
G  = XOF(hpk || pack(s), "G")
X  = G.take(n·r) as an n × r matrix; if rank X < r, take another from the same stream
E  = X J Xᵀ                         (alternating, rank exactly r)
C  = sum over k of s_k A_k, plus E
ct = pack(sup(C))
K  = H("PTI-key", hpk, pack(s), H(ct))
```

## 5. Decapsulation

1. Unpack `ct` into `C`. A malformed encoding is an error, and there is nothing secret to hide about it.
2. Compute `C'_vo = C_vv O' + C_vo` and `C'_oo = O'ᵀ C'_vo + C_ov O' + C_oo`. These are blocks of `Mᵀ C M` with `M = [[I, O'], [0, I]]`, and `C'_oo` equals the error's block `E'_oo` because every public form vanishes there.
3. If `rank C'_oo` is not `r`, reject. Otherwise let `N` be any basis of the kernel of `C'_oo` (a `d × (d - r)` matrix).
4. Solve `sum_k s_k (F_k N) = C'_vo N` for `s`. Use the first `m + 64` scalar equations, in row-major order; if those have rank below `m`, use all of them. Reject unless a solution exists and is unique.
5. Run encapsulation again from `G` onward with this `s`. If the result equals `ct`, output `K`. Otherwise output `H("PTI-reject", z, H(ct))`.

The output does not depend on which kernel basis `N` is chosen.

**Why it works.** Let `Z = Mᵀ X` and let `Z_o` be its last `d` rows. If `Z_o` has full column rank `r`, then the kernel of `E'_oo = Z_o J Z_oᵀ` is the kernel of `Z_oᵀ`. That also kills the mixed block `E'_vo`, so the real `s` solves step 4. This is `decaps_finds_s` in `lean/pti_proofs/scheme.lean`.

**Failure rate.** Decapsulation fails exactly when `Z_o` is rank-deficient, which happens with probability

```
δ = 1 - (1 - q^(0-d)) (1 - q^(1-d)) ... (1 - q^(r-1-d)),  roughly q^-(d - r + 1)
```

A failure always produces the rejection key, never a wrong key. `python/test_pti.py` checks the rate on `pti-failtest`.

## 6. Known-answer tests

For `i = 0, 1, ...`:

- `seed_i` is the first 32 bytes of `SHAKE-256("PTI-KAT-seed" || byte(i))`
- `coins_i` is the first 32 bytes of `SHAKE-256("PTI-KAT-coins" || byte(i))`

Each line of `kat/kat.txt` reads:

```
name i SHA3-256(pk) SHA3-256(ct) K Decaps(ct) Decaps(tampered ct) Decaps(ct, key from seed_{i+100})
```

The tampered ciphertext adds 1 (mod q) to the first packed element.
