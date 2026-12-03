#!/usr/bin/env python3
"""Exact-integer checks for a sensitivity analysis of LAIS Table 2."""
from fractions import Fraction

# 1 point = 0.01 percentage point. These are example distributions
# within all Table 2 rounding intervals, not reconstructed patient data.
CONTROL_PRINTED = (2270, 3510, 2110, 1260, 570, 40, 250)
TREAT_PRINTED = (2450, 4610, 780, 1410, 570, 40, 130)
CONTROL = (2268, 3508, 2108, 1259, 569, 40, 248)
TREAT = (2452, 4612, 782, 1411, 571, 41, 131)
TOTAL = 10000

def optimize(cost, forbidden=()):
    """Small exact min-cost flow; compute a possible joint distribution."""
    s, t, n = 14, 15, 16
    g = [[] for _ in range(n)]
    def edge(i, j, cap, cost0):
        forward = [j, cap, cost0, len(g[j]), cap]
        g[j].append([i, 0, -cost0, len(g[i]), 0])
        g[i].append(forward)
        return forward
    tracked = [[None] * 7 for _ in range(7)]
    for i in range(7):
        edge(s, i, CONTROL[i], 0)
        edge(i+7, t, TREAT[i], 0)
        for j in range(7):
            tracked[i][j] = edge(i, j+7, 0 if (i, j) in forbidden else TOTAL, cost(i, j))
    left = TOTAL
    while left:
        ds, prev = [10**20]*n, [None]*n
        ds[s] = 0
        for _ in range(n-1):
            change = False
            for i, adj in enumerate(g):
                if ds[i] == 10**20:
                    continue
                for k, (j, cap, wt, _, _) in enumerate(adj):
                    if cap and ds[j] > ds[i] + wt:
                        ds[j], prev[j] = ds[i]+wt, (i, k)
                        change = True
            if not change:
                break
        path, j, f = [], t, left
        while j != s:
            assert prev[j] is not None
            i, k = prev[j]
            path.append((i, k))
            f, j = min(f, g[i][k][1]), i
        for i, k in path:
            j, _, _, rev, _ = g[i][k]
            g[i][k][1] -= f
            g[j][rev][1] += f
        left -= f
    return [[e[4]-e[1] for e in r] for r in tracked]

def evaluate(a):
    assert tuple(map(sum, a)) == CONTROL
    assert tuple(map(sum, zip(*a))) == TREAT
    assert all(x >= 0 for r in a for x in r)
    worse = sum(x for i,r in enumerate(a) for j,x in enumerate(r) if j>i)
    better = sum(x for i,r in enumerate(a) for j,x in enumerate(r) if j<i)
    # Low mRS scores reflect better function.
    return worse, a[2][1], better

def main():
    assert sum(CONTROL) == sum(TREAT) == TOTAL
    for p, a in [(CONTROL_PRINTED, CONTROL), (TREAT_PRINTED, TREAT)]:
        assert all(abs(x-y) < 5 for x,y in zip(p,a))

    delta = sum(CONTROL[:3]) - sum(TREAT[:3])
    tradeoff = CONTROL[0]+CONTROL[2]-TREAT[0]-TREAT[2]
    # At the chosen marginals this lower bound is sharp both when the
    # 2->1 transition is forbidden and with the least possible worsening.
    harm = lambda i,j: int(j>i)
    step = lambda i,j: int((i,j)==(2,1))
    checks = {
        'no direct 2->1': (optimize(harm,[(2,1)]),(tradeoff,0,2116)),
        'most direct 2->1': (optimize(lambda i,j:-step(i,j)),(820,2108,2563)),
        'fewest direct 2->1 with minimum worsening':
           (optimize(lambda i,j:(TOTAL+1)*harm(i,j)+step(i,j)),(delta,tradeoff-delta,1445)),
        'most direct 2->1 with minimum worsening':
           (optimize(lambda i,j:(TOTAL+1)*harm(i,j)-step(i,j)),(delta,1326,1667)),
    }
    for name,(a,e) in checks.items():
        h,x,b=evaluate(a)
        # Some feasible optimizers tie on the third statistic.
        assert (h,x)==e[:2],(name,h,x,e)
        assert h>=delta and h+x>=tradeoff
        print(f'{name}: worse {h/100:.2f}%, direct step {x/100:.2f}%, better {b/100:.2f}%')
        for row in a:
            print(' '.join(map(str,row)))

    # Allow up to 0.05 pp rounding on each of the four reported cells.
    center = CONTROL_PRINTED[0]+CONTROL_PRINTED[2]-TREAT_PRINTED[0]-TREAT_PRINTED[2]
    assert (center-20,center+20)==(1130,1170)
    assert tradeoff==1142 and delta==38
    # Conservative net difference bound uses the published imputed
    # counts' outward half-count rounding. It allows all 14 missing
    # treatment patients to have been counted as successes and none of
    # 20 missing control patients to have been counted as successes;
    # then reverses these assignments and restores one excluded control.
    # The two arm ranges are deliberately not inferred observed counts.
    lower = (Fraction(699,2)-14)/502-(Fraction(559,2)+21)/496
    assert lower>Fraction(6,100)
    print(f'Conservative primary gap lower bound: {100*float(lower):.2f} pp')
    print('PASS')

if __name__=='__main__':
    main()
