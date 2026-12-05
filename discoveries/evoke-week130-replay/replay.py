#!/usr/bin/env python3
"""Replay arithmetic and Figure 3 digitization from public aggregate sources."""
import math
from itertools import product

# Publisher Figure 3 (Cummings et al., DOI 10.1016/S0140-6736(26)00459-9).
# Pixel rows measured in the publisher's 1961 x 1851 JPEG; increasing y is worse.
# Each tuple: trial, week, randomized A/P, plotted A/P, y=0/-12 pixels,
# upper/lower error-bar cap row centers (A, P), visual marker centers (A, P).
FIG = (
    ("EVOKE", 130, 928, 927, 419, 470, (60.5, 704.5), (486.0, 535.5), (458.5, 510.0), (512, 484)),
    ("EVOKE", 156, 928, 927, 227, 248, (60.5, 704.5), (543.5, 619.5), (612.5, 688.5), (581, 651)),
    ("EVOKE+", 130, 976, 977, 398, 428, (1028.0, 1672.0), (1340.5, 1390.5), (1425.5, 1478.0), (1366, 1452)),
    ("EVOKE+", 156, 976, 977, 208, 213, (1028.0, 1672.0), (1395.0, 1476.0), (1465.0, 1545.5), (1436, 1506)),
)

def t_p(t, df, steps=12000):
    """Two-sided Student t tail via steep but smooth cosine integral."""
    t = abs(t)
    lo = math.atan(t / math.sqrt(df))
    step = (math.pi/2 - lo) / steps
    terms = [math.cos(lo + k*step)**(df-1) * (4 if k%2 else 2)
             for k in range(1, steps)]
    integral = step/3 * (math.cos(lo)**(df-1) + math.fsum(terms))
    c = math.exp(math.lgamma((df+1)/2) - math.lgamma(df/2)) / math.sqrt(math.pi)
    return 2*c*integral

def welch(diff, a_se, p_se, a_n, p_n):
    v, w = a_se*a_se, p_se*p_se
    df = (v+w)**2/(v*v/(a_n-1)+w*w/(p_n-1))
    t = diff/math.sqrt(v+w)
    return t, df, t_p(t,df)

def reconstruct(trial, week, an, pn, a, p, axis, ac, pc, markers):
    span = (axis[1]-axis[0])/12
    mean = lambda pair: (axis[0]-sum(pair)/2)/span
    a_mean,p_mean = mean(ac),mean(pc)
    d = a_mean-p_mean
    a_se,p_se = (ac[1]-ac[0])/(2*span),(pc[1]-pc[0])/(2*span)
    t,df,pval = welch(d,a_se,p_se,a,p)
    marker_diff=(markers[1]-markers[0])/span
    assert abs(marker_diff-d) < .04
    # Conditional sensitivity: placebo unplotted outcomes average like plotted ones.
    shift_all = -d/(1-a/an)
    shift_common_eligible = [-d/(1-a/N) for N in (max(a,p),min(an,pn))]
    se=math.hypot(a_se,p_se)
    print(f"{trial:6} {week}: n {a}/{p}, means {a_mean:.3f}/{p_mean:.3f}, "
          f"SE {a_se:.3f}/{p_se:.3f}, diff {d:+.3f}, p~{pval:.4f}, marker diff {marker_diff:+.3f}")
    print(f"    unplotted active shift (full randomized) {shift_all:+.3f}; "
          f"common calendar-eligible cohort bounds {sorted(shift_common_eligible)}")
    if week == 130:
        # Perturb each cap row by +/- 2 pixels to check digitization robustness.
        xs=[]
        for da,db,dc,dd in product((-2,2),repeat=4):
            c0=(ac[0]+da,ac[1]+db); c1=(pc[0]+dc,pc[1]+dd)
            xs.append(welch(mean(c0)-mean(c1),(c0[1]-c0[0])/(2*span),
                            (c1[1]-c1[0])/(2*span),a,p)[2])
        print(f"    nominal pixel-corner p range {min(xs):.4f} to {max(xs):.4f}")
    return d,se

def main():
    # Hölscher author-posted accepted manuscript, Results, p. 4 of supplied PDF.
    a_n, p_n, a_mean, p_mean, a_spread, p_spread = 448, 433, 11.25, 9.9, 7.5, 6.6
    d=a_mean-p_mean
    literal=welch(d,a_spread,p_spread,a_n,p_n)
    alternate=welch(d,a_spread/math.sqrt(a_n),p_spread/math.sqrt(p_n),a_n,p_n)
    pooled_var=((a_n-1)*a_spread**2+(p_n-1)*p_spread**2)/(a_n+p_n-2)
    pooled_t=d/math.sqrt(pooled_var*(1/a_n+1/p_n))
    print("Author-posted numbers as labeled SEM, t/df/p:", literal)
    print("Same spreads treated as SD, t/df/p:", alternate)
    print("SD with pooled variance, t/df/p:", (pooled_t,a_n+p_n-2,t_p(pooled_t,a_n+p_n-2)))
    print("Maximum SEM for change bounded [-53,+53]:",
          53/math.sqrt(a_n-1),53/math.sqrt(p_n-1))
    assert abs(literal[2]-.8925416413)<2e-8 and abs(alternate[2]-.00463434135)<2e-8
    assert 53/math.sqrt(a_n-1)<a_spread and 53/math.sqrt(p_n-1)<p_spread
    records=[reconstruct(*f) for f in FIG]
    for j,week in enumerate((130,156)):
        pairs=[records[i] for i in (j,2+j)]
        denom = sum(1/se**2 for d,se in pairs)
        pooled = sum(d/se**2 for d,se in pairs)/denom
        width=1.96/math.sqrt(denom)
        print(f"Week {week} descriptive fixed-weight pooled diff {pooled:+.3f}, "
              f"normal 95% [{pooled-width:+.3f}, {pooled+width:+.3f}]")

if __name__ == "__main__":
    main()
