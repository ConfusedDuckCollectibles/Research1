from fractions import Fraction as F
from itertools import product

# Arm order: thrombectomy, control. Counts are analysis-cohort counts, not
# a reconstruction of individual records. References are in README.md.
ROWS = (
    ("ANGEL-ASPECT", (230, 225), (69, 26), (230, 225), (65, 36), (214, 211), (67, 56)),
    ("SELECT2", (178, 174), (36, 12), (177, 171), (40, 9), (170, 159), (77, 83)),
    ("TESLA", (152, 148), (22, 13), (151, 146), (34, 9), (144, 133), (62, 62)),
)


def bounds(n, g, assessed):
    return F(g, n), F(g + n - assessed, n)


def transport(control, treatment):
    # Outcome order: dead, dependent, independent. Row = control, column =
    # treated potential outcome. This is a synthetic witness, not trial data.
    a, b = list(control), list(treatment)
    z = [[F(0) for _ in range(3)] for _ in range(3)]

    def put(i, j, x):
        assert 0 <= x <= min(a[i], b[j])
        z[i][j] += x
        a[i] -= x
        b[j] -= x

    put(1, 1, min(a[1], b[1]))
    put(1, 0, a[1])
    for j in (2, 1, 0):
        put(2, j, min(a[2], b[j]))
    for j in range(3):
        put(0, j, b[j])
    assert not any(a + b)
    assert z[1][2] == 0
    assert list(map(sum, z)) == list(control)
    assert list(map(sum, zip(*z))) == list(treatment)
    return z


def perc(x):
    return f"{float(100*x):.4f}%"


def main():
    pop = sum(sum(row[1]) for row in ROWS)
    e0, c0, e1, c1 = [[F(0), F(0)] for _ in range(4)]
    burden = F(0)
    nine = F(0)
    for label, n, g0, m0, g1, m1, deaths in ROWS:
        w = F(sum(n), pop)
        p = [bounds(n[j], g[j], m[j])
             for g, m in [(g0, m0), (g1, m1)] for j in range(2)]
        for agg, arm in zip((e0, c0, e1, c1), p):
            for j in range(2):
                agg[j] += w * arm[j]
        # Maximum treated dependent mass and minimum control dependent mass:
        d = tuple(m1[j] - g1[j] - deaths[j] for j in range(2))
        t = (F(deaths[0], n[0]), F(d[0] + n[0] - m1[0], n[0]), F(g1[0], n[0]))
        c = (F(deaths[1] + n[1] - m1[1], n[1]), F(d[1], n[1]), F(g1[1], n[1]))
        h = max(F(0), c[1] - t[1])
        z = transport(c, t)
        assert z[1][0] + z[2][0] == h
        burden += w * h
        # Exhaust the reported missing-data margins. Alter dependent counts
        # independently; unassigned missing mass can be dead or independent.
        values = [(F(d[1]+j, n[1]) - F(d[0]+i, n[0]))
                  for i, j in product(range(n[0]-m1[0]+1), range(n[1]-m1[1]+1))]
        assert max(F(0), min(values)) == h
        nine += w * F(3, n[1])
        print(label, "minimum control-alive/treated-dead:", perc(h))
    rd0 = e0[0]-c0[1], e0[1]-c0[0]
    rd1 = e1[0]-c1[1], e1[1]-c1[0]
    delta = rd1[0]-rd0[1], rd1[1]-rd0[0]
    rr_change = e1[0]*c0[0]/(c1[1]*e0[1]), e1[1]*c0[1]/(c1[0]*e0[0])
    all_missing_failure = (e1[0]-c1[0])-(e0[0]-c0[0])
    print("Total enrolled/analysis cohort:", pop)
    print("Year-one independence risk-difference bounds:", *map(perc, rd1))
    print("One-year minus 90-day risk-difference bounds:", *map(perc, delta))
    print("Year-one relative risk / day-90 relative risk bounds:", *(f"{float(x):.6f}" for x in rr_change))
    print("All missing nonindependent; then 3 extra independent control patients per trial at year one:",
          perc(all_missing_failure), perc(all_missing_failure-nine))
    print("Fixed-mixture minimum control-alive/treated-dead:", perc(burden))
    assert rd1[0] > 0 and delta[0] < 0 < delta[1]
    assert rr_change[0] < 1 < rr_change[1]
    assert all_missing_failure > 0 > all_missing_failure-nine


if __name__ == "__main__":
    main()
