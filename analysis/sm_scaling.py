"""Run the Support-Minors (b = 1) message-recovery attack on growing instances and compare the
measured linear-system size and runtime with the cost model. No secret key is used."""
import sys, time
from math import comb, log2
import numpy as np
sys.path.insert(0, "../python")
import pti
from attacks import sm_attack

rows = []
for (q, n, m, d, r) in [(31, 24, 5, 7, 2), (31, 32, 6, 9, 2), (31, 40, 8, 11, 4), (31, 48, 9, 14, 4),
                        (31, 56, 10, 16, 4), (31, 48, 9, 14, 6), (31, 64, 11, 18, 6), (31, 72, 12, 21, 6)]:
    P = pti.Params(f"scale-{n}-{r}", q, n, m, d, r)
    pk, sk = pti.keygen(P, b"\x09" * 32)
    ct, K = pti.encaps(pk, b"\x0a" * 32)
    s_true = pti.Xof(q, b"\x0a" * 32, b"s").take(m)
    npr = next(x for x in range(r + 1, n + 1) if n * comb(x, r + 1) >= (m + 1) * comb(x, r) - 1)
    unknowns = (m + 1) * comb(npr, r)
    t0 = time.perf_counter()
    s, shape, rk = sm_attack(pk, ct, npr)
    dt = time.perf_counter() - t0
    ok = s is not None and np.array_equal(s, s_true)
    model = log2(3 * (m + 1) * (r + 1)) + 2 * log2(unknowns)
    rows.append((model, dt))
    print(f"n={n} m={m} r={r}: n'={npr}, unknowns {unknowns}, system {shape[0]}x{shape[1]} rank {rk}, "
          f"model cost 2^{model:.1f}, measured {dt:.2f}s, s recovered: {ok}", flush=True)
x = np.array([a for a, _ in rows]); y = np.log2([max(b, 1e-3) for _, b in rows])
slope, icpt = np.polyfit(x, y, 1)
print(f"fit: log2(seconds) = {slope:.2f} * model + {icpt:.1f}   (slope near 1 means the model tracks real cost)")
