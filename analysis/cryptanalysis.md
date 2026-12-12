# cryptanalysis of pti-kem

This is the attack analysis behind the parameter sets: every attack considered, what it costs at each level, the experiments that check the cost models against real attacks, and the parameter change it led to.

All costs are log₂ of operations. Where a model had to pick between an optimistic and a pessimistic assumption, it picked the one that favors the attacker.

## Summary

No attack found breaks any level. The cheapest attack at every level is Support-Minors, a MinRank attack on the ciphertext.

| Set | Best classical attack | Best quantum attack | Target |
| --- | --- | --- | --- |
| pti-128 | 129.9 | 129.9 | 128 |
| pti-192 | 197.7 | 195.2 | 192 |
| pti-256 | 259.0 | 256.6 | 256 |

Key recovery, meaning finding the hidden subspace `V` from the public key, costs more than 2^400 at every level.

## Attacks on the message (MinRank on the ciphertext)

The ciphertext is `C = s_1 A_1 + ... + s_m A_m + E` with `E` of rank `r`. Recovering `s` without the key means finding a combination of the matrices `C, A_1, ..., A_m` with rank at most `r`. That is a MinRank instance with `m + 1` alternating `n × n` matrices.

| Attack | pti-128 | pti-192 | pti-256 | Notes |
| --- | --- | --- | --- | --- |
| Support-Minors | **129.9** | **197.7** | **259.0** | Bardet et al. 2020, degree b up to 30, hybrid guessing of coefficients, Block-Wiedemann |
| Pfaffian modeling | 222.4 | 383.6 | 537.9 | rank ≤ r holds exactly when every principal Pfaffian of order r+2 vanishes; these have half the degree of minors |
| kernel search | 566.9 | 1040.0 | 1502.3 | improved version that guesses a small subspace meeting the kernel |
| guessing `s` | 289.0 | 458.9 | 618.3 | |

Support-Minors is the strongest because these instances have few matrices (`m ≈ n / log n`) and many rows, which is exactly where it does best. Its optimum sits at degree b = 5, 8 and 11 for the three levels.

**Cross-check with CryptographicEstimators 2.1.1.** On a small instance (q = 251, n = 64, 13 matrices, r = 10) our Support-Minors model gives 2^32.5 against the estimator's 2^38.5. For the new pti-128 its kernel search gives 2^596.7 against our 2^566.9. Both times our model is the cheaper one, which is the safe direction. The estimator's own Support-Minors search is too slow to finish at full size.

## Attacks on the key (finding the hidden subspace)

| Attack | pti-128 | pti-192 | pti-256 | Notes |
| --- | --- | --- | --- | --- |
| wedge attack | 436.5 | 641.3 | 819.5 | Ran, Eurocrypt 2026: Plücker-coordinate linear system; our model is stronger than the real attack on UOV parameters |
| wedge attack on key plus ciphertext | does not apply | does not apply | does not apply | the forms and a ciphertext share a planted subspace of dimension d − r, too small to give enough equations |
| direct algebraic recovery | 7991 | 15327 | 23175 | solve the quadratic equations linking the secret basis `O'` to the public blocks, using any t of its columns; semi-regular Gröbner estimate |
| building `V` vector by vector | 6477 | 12236 | 18421 | the approach of the original paper |

Structural attacks that would be fast don't apply:

- Kipnis-Shamir and intersection-type attacks, and the paper's own polynomial-time algorithms, need `d ≥ n/3` or `d ≥ n/2`. Here `d = ⌈n / 3.5⌉`.
- A rank-defect test would need `m > n − d`.
- Random alternating tuples have no isotropic subspace of dimension `r + 1` at these sizes, so a ciphertext restricted to a random isotropic subspace reveals nothing.

## Quantum attackers

Grover's algorithm halves the exponent of any brute-force guessing step. Algebraic attacks, which are mostly large linear systems, get no known quantum speedup. Applying that to every attack above:

- kernel search, guessing `s` and the vector-by-vector key search lose half their exponent but stay far above target;
- Support-Minors loses half of its hybrid guessing step.

Under the original parameters, Support-Minors at level 1 guessed one coefficient of `s`, which put the quantum cost at 2^127.5, just under 128. That finding is why the parameters changed (see below).

## Other attack routes

- **Decryption failures (CCA).** The scheme uses the Fujisaki-Okamoto transform with implicit rejection. A failure happens with probability 2^-133.8, 2^-193.2 and 2^-257.6 for the three levels, independent of the message and the key. An attacker making 2^64 hash queries has a negligible chance of finding one.
- **Many ciphertexts under one key.** Each ciphertext uses fresh `s` and `E`. Combining two ciphertexts restricted to `V` gives an error of rank up to `2r > d`, which reveals nothing, so there's no gain from collecting ciphertexts.
- **Side channels.** The Python code isn't constant-time. This is out of scope for the math but matters for any real implementation.

## Experiments

All scripts are in this folder and run in CI.

**The binding attack works exactly as modeled** (`attacks.py`, `sm_scaling.py`). Support-Minors recovers `s` from the public key and ciphertext alone on 8 instances of growing size. Each time it succeeds at exactly the number of columns the model requires and fails one column below. Measured runtime grows with the model's cost estimate (fitted slope 0.82 on a log scale), so the model's growth rate matches reality.

**Pfaffian modeling works** (`attacks.py`). On a rank-2 instance, linearized Pfaffians recover `s` exactly.

**The alternating structure doesn't help the attacker** (`attacks.py`, `sm_b2.py`, `sm_b3.py`). We built Support-Minors systems for alternating instances like ours and for generic instances of the same size, and compared how many independent equations each gives the attacker:

| Degree | Instances | Alternating gave more | Alternating gave fewer |
| --- | --- | --- | --- |
| b = 1 | 6 | 0 | 0 |
| b = 2 | 6 | 0 | 2 |
| b = 3 | 6 | 0 | 4 |

The generic estimates are therefore not optimistic at these degrees, and the alternating structure increasingly works against the attacker. The real attack runs at b = 5 to 11, too large to test directly, so this remains an open question rather than a proof.

## Parameter change

The analysis led to new parameters. Every level now has equal or higher security, both classical and quantum, and smaller keys and ciphertexts.

| Set | Before (C = 4) | After (C = 3.5) |
| --- | --- | --- |
| pti-128 | n = 576, 129.9 classical / 127.5 quantum, 509 KB total | n = 496, 129.9 / 129.9, 427 KB total |
| pti-192 | n = 976, 194.5 / 194.5, 2131 KB total | n = 872, 197.7 / 195.2, 1988 KB total |
| pti-256 | n = 1440, 256.2 / 256.2, 6222 KB total | n = 1248, 259.0 / 256.6, 5332 KB total |

The secret subspace is now `d = ⌈n / 3.5⌉` instead of `⌈n / 4⌉`. That is still inside the regime of the original paper's conjecture (C ≥ 3), and still below the `n / 3` threshold where intersection-type attacks begin. A larger subspace does help key-recovery attacks: the wedge attack at level 1 drops from 2^508 to 2^436, which still leaves more than 300 bits of margin over the message attack.

`param_search.py` reproduces the search: for a level, a value of C and a field size, it returns the smallest `n` for which every modeled attack, classical and quantum, costs at least the target.

## Open questions

- Support-Minors on alternating instances at the degrees the real attack uses (5 to 11) hasn't been measured, only extrapolated from degrees 1 to 3.
- Decisional alternating MinRank with few matrices is a new assumption and deserves study by MinRank specialists.
- Refinements of the wedge attack (Merz and Ran 2026, the extended wedge attack) aren't modeled exactly. The margin on key recovery is large, but it is unchecked.
