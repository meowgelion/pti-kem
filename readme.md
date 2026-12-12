# pti-kem

[![ci](https://github.com/meowgelion/pti-kem/actions/workflows/ci.yml/badge.svg)](https://github.com/meowgelion/pti-kem/actions/workflows/ci.yml)

This is me testing a construction based on [The planted tensor problem over finite fields: algorithms and cryptography](https://arxiv.org/abs/2609.31256) by Liu, Qiao, Tang and Zhang (2026). Their paper introduces the planted totally isotropic subspace problem and leaves public-key encryption from it as an open question. pti-kem is a key encapsulation mechanism (KEM) built on that problem: the secret key is a hidden totally isotropic subspace of a random alternating bilinear map, with the public key drawn from the planted model in their paper.

**This is research code.** Nobody outside this project has tried to break it yet, so please don't use it to protect real data. If you need post-quantum encryption today, use ML-KEM (FIPS 203).

## How it works

You can think of the public key as a stack of `m` random-looking skew-symmetric matrices `A_1 ... A_m`. They hide a secret: there is one subspace `V`, a quarter of the full dimension, on which every one of them vanishes. For any two vectors `x` and `y` in `V`, `xᵀ A_k y = 0` for every `k`. The secret key is `V`.

To encrypt, the sender picks secret coefficients `s`, mixes the public matrices with them and adds a noise matrix `E` of low rank:

```
C = s_1 A_1 + ... + s_m A_m + E
```

To decrypt, the receiver looks at `C` only on the subspace `V`. Every public matrix vanishes there, so all that's left is the noise. Because the noise has low rank, its kernel gives a set of linear equations, and solving them returns the sender's exact `s`. The shared key is a hash of `s`.

Someone without `V` has two options. They can try to find `V`, which is the planted totally isotropic subspace problem of Liu, Qiao, Tang and Zhang. Or they can try to pull `s` out of `C` directly, which is a MinRank problem over alternating matrices. Both are believed to be hard at these sizes.

The scheme uses the Fujisaki-Okamoto transform with implicit rejection, so a tampered ciphertext gets a random-looking key instead of an error.

## What has been checked

**The math is machine-checked.** `lean/pti_proofs/scheme.lean` has 12 theorems proven in Lean 4 with Mathlib. Together they show:

- key generation really outputs alternating matrices that all vanish on `V`;
- the noise is alternating, and restricted to `V` it has rank at most `r`;
- restricting a ciphertext to `V` leaves only the noise;
- the sender's `s` always solves the decryption equations, and is the only solution when the decryptor's rank check passes.

The theorems use only Lean's three standard axioms and contain no `sorry`. CI checks this on every push.

**The code is tested.** `python/test_pti.py` runs round trips at all three security levels. It also checks that tampered ciphertexts, wrong keys and malformed inputs are rejected, and that the measured decryption failure rate matches the formula.

**The attacks are real.** `analysis/attacks.py` runs the strongest attack (Support-Minors) on small instances. It recovers `s` at exactly the threshold the cost model predicts and fails one step below it. `analysis/sm_b2.py` and `analysis/sm_b3.py` check that the alternating structure doesn't give the attacker extra equations compared with a generic instance.

## Parameters

All three sets follow the regime of the original paper: `m = ⌈n / log₂ n⌉` public matrices and a secret subspace of dimension `d = ⌈n / 3.5⌉`, over the field with 31 elements.

| Set | n | m | d | r | Public key | Ciphertext | Failure rate | Best attack (classical / quantum) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| pti-128 | 496 | 56 | 142 | 116 | 350 KB | 77 KB | 2^-134 | 2^129.9 / 2^129.9 |
| pti-192 | 872 | 90 | 250 | 212 | 1.75 MB | 237 KB | 2^-193 | 2^197.7 / 2^195.2 |
| pti-256 | 1248 | 122 | 357 | 306 | 4.8 MB | 486 KB | 2^-258 | 2^259.0 / 2^256.6 |

The secret key is always 32 bytes. Keys and ciphertexts are big, in the range of Classic McEliece public keys. The few-matrices regime is what makes ciphertexts easier to attack, so the dimensions have to grow to compensate.

Every known attack I modeled, and what it costs at each level (log₂ of operations, classical):

| Attack | Goes after | pti-128 | pti-192 | pti-256 |
| --- | --- | --- | --- | --- |
| Support-Minors (Bardet et al. 2020) | the message | 129.9 | 197.7 | 259.0 |
| Pfaffian modeling | the message | 222.4 | 383.6 | 537.9 |
| kernel search | the message | 566.9 | 1040.0 | 1502.3 |
| guessing `s` | the message | 289.0 | 458.9 | 618.3 |
| wedge attack (Ran, Eurocrypt 2026) | the secret subspace | 436.5 | 641.3 | 819.5 |
| direct algebraic key recovery | the secret subspace | 7991 | 15327 | 23175 |
| building `V` vector by vector | the secret subspace | 6477 | 12236 | 18421 |

The full analysis, including quantum costs and the experiments behind these numbers, is in [analysis/cryptanalysis.md](analysis/cryptanalysis.md). The cost models lean toward the attacker wherever there was a choice to make. The numbers are stored in `analysis/final_params.json`.

The parameters changed once already. An earlier version used `d = ⌈n / 4⌉`, and the cryptanalysis showed that pti-128 fell to 2^127.5 against a quantum attacker. The current sets have equal or better security at every level, classical and quantum, with keys and ciphertexts 7 to 16% smaller.

## Security

Correctness is proven. Security is not, and can't be yet. It rests on two assumptions:

1. **Planted subspace (decision).** The public key looks like random alternating matrices. This is the decision conjecture from the original paper, with one small difference: the subspace here is required to avoid a fixed coordinate subspace, which shifts the distribution by at most `1/(q-1)`.
2. **Alternating MinRank (decision).** A random combination of random alternating matrices plus low-rank alternating noise looks like a random alternating matrix.

Under those two assumptions the scheme is IND-CPA secure, by a three-step hybrid argument in the random oracle model, and the Fujisaki-Okamoto transform lifts that to IND-CCA. Full statements and proofs are in the write-up.

What's still open:

- Alternating MinRank with few matrices hasn't been studied before. The experiments only cover low attack degrees, while the best attack runs at degrees 5 to 11.
- The original paper's conjecture is asymptotic, so the concrete numbers are extrapolations from known attacks.
- Refinements of the wedge attack (Merz and Ran, 2026) aren't modeled exactly, although key recovery has a margin of over 380 bits.
- The implementation is pure Python. It isn't constant-time and hasn't been audited.

If you find an attack, please open an issue.

## Running it

```bash
pip install numpy pytest

cd python
pytest -q                        # all tests, about a minute
python pti.py bench pti-128      # time one key generation, encapsulation and decapsulation

cd ../analysis
python attacks.py                # break small instances with Support-Minors and Pfaffians
python sm_scaling.py             # run Support-Minors on growing instances against the cost model
python cryptanalysis.py pti-128  # every attack, classical and quantum, for one level

cd ../lean
lake exe cache get && lake build # check the proofs (needs elan)
```

From Python:

```python
import pti
P = pti.PARAMS["pti-128"]
pk, sk = pti.keygen(P)
ciphertext, key = pti.encaps(pk)
assert pti.decaps(sk, ciphertext) == key
```

## Layout

```
spec.md                    byte-level specification
python/pti.py              reference implementation
python/test_pti.py         tests
lean/pti_proofs/           machine-checked proofs
analysis/cryptanalysis.md  the full attack analysis
analysis/costs.py          attack cost models
analysis/cryptanalysis.py  extra attacks (direct key recovery, quantum costs) and the per-level report
analysis/attacks.py        attacks on small instances
analysis/sm_scaling.py     Support-Minors on growing instances vs the model
analysis/sm_b2.py, sm_b3.py   alternating vs generic Support-Minors at degrees 2 and 3
analysis/param_search.py   finds the smallest parameters for a security level
kat/kat.txt                known-answer test vectors
```

Lean needs its config files to be named `lean-toolchain` and `lake-manifest.json`, so those two can't follow the snake_case naming.

## Authors

[meowgelion](https://github.com/meowgelion) and Claude (Anthropic).

## License

No license has been chosen yet.
