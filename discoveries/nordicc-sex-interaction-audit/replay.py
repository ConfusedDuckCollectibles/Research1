"""NordICC version-of-record Figure 3C/D and Appendix Table S2; stdlib."""
from fractions import Fraction as F
from math import erfc, log, sqrt

ROWS = {
    # Pairs are number at risk : censored since preceding annual point.
    'women invited': '14063:0 13967:74 13878:79 13775:91 13660:109 13531:117 13416:106 13298:107 13165:121 13014:137 12836:169 11843:984 11426:401 8492:2915',
    'women control': '28119:0 27949:152 27764:161 27566:171 27337:206 27107:200 26835:238 26553:248 26291:239 26007:255 25665:309 23630:2002 22805:792 16929:5846',
    'men invited': '14154:0 13980:136 13804:154 13617:170 13444:161 13242:192 13029:202 12815:205 12613:190 12337:258 12074:248 10879:1182 10385:477 7551:2814',
    'men control': '28247:0 27925:282 27603:294 27214:365 26842:346 26409:394 25967:402 25497:428 25051:398 24568:436 24023:491 21630:2336 20631:949 14981:5604',
}
# Units: 1 / 10,000 of probability = 0.01 percentage points.
PRINTED = dict(zip(ROWS, [124, 143, 169, 219]))
TOTALS = dict(zip(ROWS, [161, 371, 214, 541]))


def bounds(name):
    rows = [tuple(map(int, pair.split(':'))) for pair in ROWS[name].split()]
    # Two legal extreme orders within each year. Exact fractions for both.
    survival_first = survival_last = F(1)
    greenwood_min = F(0)
    events_total = 0
    for (n, _), (last, censored) in zip(rows, rows[1:]):
        e = n - last - censored
        assert 0 <= e <= n - censored
        events_total += e
        survival_first *= F(n-e, n)
        survival_last *= F(last, n-censored)
        greenwood_min += F(e, n*(n-e))
    assert events_total == TOTALS[name]
    midpoint = F(PRINTED[name], 10000)
    lo = max(1-survival_first, midpoint-F(1, 20000))
    hi = min(1-survival_last, midpoint+F(1, 20000))
    assert 0 < lo <= hi < 1
    # Marginal standard errors for risk and log risk, bounded below.
    se = (1-hi)*sqrt(greenwood_min)
    return lo, hi, float(se), float(se/hi)


def replay():
    result = {key: bounds(key) for key in ROWS}
    f1, f0, m1, m0 = [result[name] for name in ROWS]
    rlo = m1[0]*f0[0]/(m0[1]*f1[1])
    rhi = m1[1]*f0[1]/(m0[0]*f1[0])
    dlo = m1[0]-m0[1]-f1[1]+f0[0]
    dhi = m1[1]-m0[0]-f1[0]+f0[1]
    zlog = max(abs(log(rlo)), abs(log(rhi))) / sqrt(sum(x[3]**2 for x in result.values()))
    zrd = max(abs(dlo), abs(dhi)) / sqrt(sum(x[2]**2 for x in result.values()))
    print(f"Men/women ratio of risk ratios: [{float(rlo):.6f}, {float(rhi):.6f}]")
    print(f"Men minus women risk-difference contrast: [{100*float(dlo):+.3f}, {100*float(dhi):+.3f}] percentage points")
    print(f"Independent-cell Greenwood log-RR |z| <= {zlog:.6f}; two-sided Wald p >= {erfc(zlog/sqrt(2)):.6f}")
    print(f"Independent-cell Greenwood additive |z| <= {zrd:.6f}; two-sided Wald p >= {erfc(zrd/sqrt(2)):.6f}")
    # Check the telescoping variance lower bound by explicit risk-set products.
    for name in ROWS:
        rows = [tuple(map(int, pair.split(':'))) for pair in ROWS[name].split()]
        eventwise = F(0)
        compact = F(0)
        for (n, _), (last, censored) in zip(rows, rows[1:]):
            e = n-last-censored
            eventwise += sum((F(1, r*(r-1)) for r in range(n, n-e, -1)), F(0))
            compact += F(e, n*(n-e))
        assert eventwise == compact


if __name__ == "__main__":
    replay()
