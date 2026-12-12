import sys
from math import ceil, log2
from costs import report
lam, n0 = int(sys.argv[1]), int(sys.argv[2]); q = 31; C = 4.0
for n in range(n0, 3000, 8):
    m = ceil(n / log2(n)); d = ceil(n / C)
    r = d + 1 - ceil((lam + 1) / log2(q)); r -= r % 2
    R = report(q, n, m, d, r, lam)
    print(f"q={q} n={n} m={m} d={d} r={r} sec={R['security']:.1f} fail=2^{R['fail_log2']:.0f} ct={R['ct_bytes']} pk={R['pk_bytes']} ok={R['ok']} | " +
          " ".join(f"{k}={v[0]:.0f}{v[1] if k=='support_minors' else ''}" for k, v in R['attacks'].items()), flush=True)
    if R["ok"]: break
