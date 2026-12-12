#!/usr/bin/env python3
"""Regroup the published AMOC scenario endpoints; never treat models as IID."""
import hashlib
import json
import sys
from collections import defaultdict
from fractions import Fraction as Q

import netCDF4
import numpy as np

EXPECTED = '819423e22fb99381a280fc1c83bd81f63eb43375d898f7de220edb2d5074fe24'
GROUPS = {'annual/1850–1899': (15, ''), 'annual/1991–2020': (22, '_tref-pd'),
          'winter/1850–1899': (18, '_season-djf'), 'winter/1991–2020': (19, '_season-djf_tref-pd')}
SCENARIOS = ('ssp126', 'ssp245', 'ssp370')
RAW = {'CESM2', 'GISS-E2-1-G', 'MPI-ESM1-2-LR'}
LEVELS = (25, 50, 75, 100)


def extract(path):
    with open(path, 'rb') as source:
        assert hashlib.file_digest(source, 'sha256').hexdigest() == EXPECTED
    with netCDF4.Dataset(path) as root:
        results = {}
        for key, (i, suffix) in GROUPS.items():
            group = root[f'json{i}']
            assert group.filename == f'cmip_range_fig3_sdep-pooled{suffix}_fit_stats.json'
            data = json.loads(group.text, parse_float=Q)
            assert len(data) == 35 and 'EU' in data
            results[key] = data
        return results


def assess(regions, direct):
    # Implementation 1: exact rational crossing events. The indicator in an
    # open interval changes at each zero, with jumps in either direction.
    event = defaultdict(lambda: defaultdict(int))
    rows = {}
    for r, models in regions.items():
        assert not direct or RAW <= models.keys()
        v = [(m['25.0'], m['75.0']) for name, m in models.items() if not direct or name in RAW]
        assert v
        rows[r] = v
        for p, q in v:
            if p == q:
                continue
            x = 25 - 50 * p / (q - p)
            if 0 < x < 100:
                event[x][r] += 1 if q < p else -1
    req = {r: len(v) if direct else len(v) // 2 + 1 for r, v in rows.items()}
    first = None
    tally = {r: sum((3*p-q < 0) or (3*p-q == 0 and q < p) for p,q in v) for r,v in rows.items()}
    max_regions = 0
    points = [Q(0), *sorted(event), Q(100)]
    for x in points[:-1]:
        for r, inc in event.get(x, {}).items():
            tally[r] += inc
        n = sum(tally[r] >= req[r] for r in rows)
        max_regions = max(max_regions, n)
        if n >= 18 and first is None:
            first = x
    fixed = {str(w): sum(sum((75-w)*p+(w-25)*q < 0 for p,q in v) >= req[r]
                            for r,v in rows.items()) for w in LEVELS}

    # Implementation 2: evaluate every open interval midpoint directly using
    # the two endpoint temperatures, not the event updates or their roots.
    a = np.array([(float(p),float(q)) for v in rows.values() for p,q in v])
    sizes = np.array([len(v) for v in rows.values()]); starts = np.r_[0, sizes.cumsum()[:-1]]
    need = sizes if direct else sizes//2+1
    slope = (a[:,1]-a[:,0])/50
    q0 = a[:,0] - 25*slope
    zeros = np.divide(-q0, slope, where=slope!=0, out=np.full(len(slope), np.inf))
    bounds = np.unique(np.r_[0,zeros[(zeros>0)&(zeros<100)],100])
    test = (bounds[:-1]+bounds[1:])/2
    def counts(x):
        x = np.asarray(x)[:,None]
        negative = ((75-x)*a[:,0]+(x-25)*a[:,1])<0
        return (np.add.reduceat(negative, starts, axis=1)>=need).sum(axis=1)
    probe = counts(test); hit = np.where(probe>=18)[0]
    assert np.array_equal(counts(LEVELS), list(fixed.values()))
    assert int(max(probe)) == max_regions
    assert (first is None) == (len(hit)==0)
    if first is not None:
        assert abs(float(first)-bounds[hit[0]]) < 1e-8
    return {'countries_at_levels': fixed, 'max_on_open_intervals': max_regions,
            'first_open_interval_with_18': None if first is None else round(float(first),8)}


def main(path):
    data = extract(path)
    results = {}
    for key, group in data.items():
        results[key] = {}
        for s in SCENARIOS:
            rows = {r:v['members_dT'][s] for r,v in group.items() if r!='EU'}
            results[key][s] = {'country_count': len(rows), 'all_available':assess(rows,False),
                               'three_direct':assess(rows,True)}
    # Holding the scenario, modeled warming/weakening and sensitivity fixed:
    # match every point in the two baselines and check the same additive delta
    # at both anchors. Includes the aggregate region, which is not a vote.
    pairing = {}
    for season in ('annual','winter'):
        pi,pd = (data[season+'/'+ref] for ref in ('1850–1899','1991–2020'))
        pairs = []
        for r in pi:
            for s in SCENARIOS:
                p,q = pi[r]['members_dT'][s],pd[r]['members_dT'][s]
                assert p.keys()==q.keys()
                for m in p:
                    d25,d75=(p[m][x]-q[m][x] for x in ('25.0','75.0'))
                    assert min(d25,d75)>0
                    pairs.append(abs(d25-d75))
        assert max(pairs)<Q(1,10**12)
        pairing[season]={'matched_model_country_scenario_points':len(pairs),
                         'max_baseline_shift_discrepancy_across_anchors':float(max(pairs))}
    print(json.dumps({'matching_checks':pairing,'results':results},indent=2,ensure_ascii=False))


if __name__ == '__main__':
    main(sys.argv[1])
