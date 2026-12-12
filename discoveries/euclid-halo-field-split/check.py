#!/usr/bin/env python3
"""Reproduce arithmetic from the printed bin summaries, not the Euclid fits."""
from math import erfc, sqrt

EARLY = [[0.2,0.049,0.048],[0.141,0.036,0.037],[0.165,0.042,0.043],[0.178,0.069,0.071],[0.109,0.033,0.034],[0.152,0.032,0.033],[0.638,0.28,0.274],[0.051,0.051,0.053],[0.179,0.044,0.043]]
LATE = [[0.138,0.111,0.112],[0.2,0.119,0.124],[0.373,0.189,0.189],[-0.017,0.139,0.139],[0.006,0.131,0.131],[0.039,0.213,0.21],[-0.335,0.283,0.289],[0.128,0.146,0.143],[0.094,0.226,0.226]]

def summarize(rows):
    xs = [x for x, _, _ in rows]
    ss = [(plus + minus) / 2 for _, plus, minus in rows]
    ww = [s**-2 for s in ss]
    sw = sum(ww)
    a = [w / sw for w in ww]
    mean = sum(w * x for w, x in zip(a, xs))
    diag = sqrt(sum((w * s)**2 for w, s in zip(a, ss)))
    worst = sum(w * s for w, s in zip(a, ss))
    assert abs(diag - sw**-.5) < 1e-14
    return mean, diag, worst

def report(name, rows):
    x, s, u = summarize(rows)
    print(f"{name:23s} f={x:+.6f}, diagonal SE={s:.6f}, max SE={u:.6f}, "
          f"diagonal ratio={x/s:.3f}, max-SE ratio={x/u:.3f}")
    return x, s, u

early = report("Early, all", EARLY)
report("Early, omit z<0.4", EARLY[3:])
late = report("Late, all", LATE)
report("Late, z<0.4 only", LATE[:3])
report("Late, omit z<0.4", LATE[3:])

for name, x, s in (("Early N-S", .015, .035), ("Late N-S", .430, .102)):
    print(f"{name:23s} {x/s:.4f} printed error units; Gaussian two-sided p={erfc(abs(x/s)/sqrt(2)):.6g}")

# The largest possible SE is attained if errors are perfectly positively correlated.
# Rounding sensitivity: conservative bound using worst bounds separately for the
# numerator of mean/maxSE = sum(x/s^2) / sum(1/s), and for its denominator.
for label, rows in (("all early", EARLY), ("higher-z early", EARLY[3:])):
    safe = sum((x-.0005)/(((u+l)/2+.0005)**2) for x,u,l in rows)
    safe /= sum(1/((u+l)/2-.0005) for _,u,l in rows)
    assert safe > 3
    print(f"Conservative rounding-aware lower ratio ({label}): {safe:.3f}")

# Standalone early/late difference using only the reported pooled numbers.
assert abs((.145-.100)/abs(.051-.015)-1.25) < 1e-12
# Fig. 6/7 reconstruction checks to the displayed precision up to rounding.
assert abs(early[0]-.145)<.001 and abs(early[1]-.015)<.001
assert abs(late[0]-.100)<.002 and abs(late[1]-.051)<.001
assert abs(summarize(LATE[3:])[0]-.020)<.001
assert 4.18 < (.430-.0005)/(.102+.0005)
