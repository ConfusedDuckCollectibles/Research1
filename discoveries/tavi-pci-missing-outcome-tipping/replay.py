#!/usr/bin/env python3
"""Public aggregate-count reconstruction, not a patient-level analysis."""
from math import erfc, log, log1p, sqrt
from fractions import Fraction as Q
from itertools import product
import json

margin = Q(33, 500)
critical = 1.959963984540054
alpha = .025


def constrained_risk(x, n, y, m, d):
    """p0 at the null-risk difference d=p1-p0; strict concavity."""
    a, b = max(0., -d), min(1., 1-d)
    for _ in range(55):
        q = (a+b)/2
        p = q+d
        slope = x/p-(n-x)/(1-p) + y/q-(m-y)/(1-q)
        if slope > 0:
            a = q
        else:
            b = q
    return (a+b)/2


def another_fit(x, n, y, m, d):
    """Derivative-free maximizing the two-binomial log likelihood."""
    a, b = max(0., -d), min(1., 1-d)
    def objective(q):
        p = q+d
        return x*log(p)+(n-x)*log1p(-p)+y*log(q)+(m-y)*log1p(-q)
    for _ in range(60):
        c, e = (2*a+b)/3, (a+2*b)/3
        if objective(c) < objective(e):
            a = c
        else:
            b = e
    return (a+b)/2


def z(x, n, y, m, d, fit=constrained_risk):
    q = fit(x, n, y, m, d)
    p = q+d
    return (x/n-y/m-d) / sqrt(p*(1-p)/n + q*(1-q)/m)


def upper(x, n, y, m):
    a,b = -.20,.20
    for _ in range(52):
        d = (a+b)/2
        if z(x,n,y,m,d) < -critical:
            b = d
        else:
            a = d
    return (a+b)/2


def record(x,n,y,m):
    zz = z(x,n,y,m,float(margin))
    other = z(x,n,y,m,float(margin),another_fit)
    assert abs(zz-other) < 5e-7
    rd = Q(x,n)-Q(y,m)
    return {'assigned_events_valve_first': x, 'denominator_valve_first': n,
            'assigned_events_pci_first':y, 'denominator_pci_first':m,
            'difference_pp':round(100*float(rd),6),
            'upper_score_limit_pp':round(100*upper(x,n,y,m),6),
            'one_sided_p':round(erfc(-zz/sqrt(2))/2,7),
            'passes_margin':zz < -critical}


obs = record(105,473,112,463)
assert obs['passes_margin'] and round(obs['one_sided_p'],4)==.0009
assert round(obs['upper_score_limit_pp'],1)==3.4
grid = {}
for a,b in product(range(26),repeat=2):
    v = record(105+a,498,112+b,488)
    # Verify the entire cut, not just the reported neighboring case.
    assert v['passes_margin'] == (a-b <= 15)
    grid[a,b] = v
missing_cases = {'paper_split_20_5':grid[20,5], 'shift_one_21_4':grid[21,4],
                 'all_excess_25_0':grid[25,0], 'least_excess_0_25':grid[0,25],
                 'balanced_25_25':grid[25,25]}
assert sum(not r['passes_margin'] for r in grid.values()) == 55
assert max(r['difference_pp'] for r in grid.values()) < 6.6
tipping = {str(b): min((a for a in range(26) if not grid[a,b]['passes_margin']),default=None)
           for b in range(26)}
# Exact rational point-risk identification interval, no assumed event rates.
rd_lower = Q(105,498)-Q(137,488)
rd_upper = Q(130,498)-Q(112,488)
assert round(100*float(rd_lower),6) == min(x['difference_pp'] for x in grid.values())
assert round(100*float(rd_upper),6) == max(x['difference_pp'] for x in grid.values())
out={'observed':obs,'selected_completions':missing_cases,
     'failing_count_pairs':55, 'total_count_pairs':676,
     'first_failing_valve_first_count_by_pci_first_count':tipping,
     'all_completions_crude_point_difference_pp':[float(100*rd_lower),float(100*rd_upper)]}
print(json.dumps(out,indent=2))
