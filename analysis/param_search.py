"""Smallest parameters (by public key + ciphertext bytes) for a target level, requiring every
modeled attack, classical and quantum (Grover on the guessing part), to cost at least 2^lam."""
import sys
from math import ceil, log2
from costs import report
from cryptanalysis import quantum

lam = int(sys.argv[1]); C = float(sys.argv[2]); q = int(sys.argv[3]); n0 = int(sys.argv[4])
for n in range(n0, 4000, 8):
    m = ceil(n / log2(n)); d = ceil(n / C)
    r = d + 1 - ceil((lam + 1) / log2(q)); r -= r % 2
    if r <= 0:
        continue
    R = report(q, n, m, d, r, lam)
    qmin = min(quantum(R["attacks"]).values())
    ok = R["ok"] and qmin >= lam
    print(f"C={C} q={q} n={n} m={m} d={d} r={r} classical={R['security']:.1f} quantum={qmin:.1f} "
          f"ct={R['ct_bytes']} pk={R['pk_bytes']} total={R['ct_bytes'] + R['pk_bytes']} ok={ok}", flush=True)
    if ok:
        break
