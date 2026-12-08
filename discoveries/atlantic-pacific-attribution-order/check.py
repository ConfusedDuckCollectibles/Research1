from csv import DictReader
from collections import defaultdict
from decimal import Decimal as D
from math import sqrt
from pathlib import Path
from scipy.stats import t

root = Path(__file__).resolve().parent
rows = defaultdict(dict)
for r in DictReader((root/'model.csv').open()):
    rows[r['model'], int(r['year'])][r['run']] = (D(r['mean_C']), float(r['ensemble_SD_C']), int(r['n']))

result = {}
for key, d in rows.items():
    h, p, a, b = [d[x][0] for x in ('HIST', 'TP', 'NA', 'BOTH')]
    i = (b-p)-(a-h)
    na_share = ((a-h)+(b-p))/2
    tp_share = ((p-h)+(b-a))/2
    assert na_share+tp_share == b-h
    assert i == (b-a)-(p-h) == (b-h)-((p-h)+(a-h))
    v = [(s*s/n,n) for _,s,n in d.values()]
    result[key] = (float(i), v)
    print(*key, 'NA:', a-h, b-p, 'TP:', p-h, b-a, 'joint:', b-h,
          'interaction:', i, 'balanced NA and TP:', na_share, tp_share)

def uncertainty(i, args):
    V = sum(v for v,n in args)
    df = V**2/sum(v*v/(n-1) for v,n in args)
    half = t.ppf(.975,df)*sqrt(V)
    worst = sum(sqrt(v) for v,n in args)
    print('delta, SE (independent), df, 95% CI, SE upper bound (unknown covariance):',
          *[f'{x:.5f}' for x in [i, sqrt(V), df, i-half,i+half,worst]])
for key, (v, args) in result.items():
    print(*key,end=': ')
    uncertainty(v,args)
for year in [2023,2024]:
    a,av=result['MIROC6',year]
    b,bv=result['CM2.1',year]
    print('MIROC6 minus CM2.1',year,end=': ')
    uncertainty(a-b,av+bv)

row2 = defaultdict(dict)
for r in DictReader((root/'regions.csv').open()):
    row2[int(r['year'])][r['run']] = [D(r[c]) for c in (
        'north_extratropics_C','south_extratropics_C','tropics_C','global_C')]
for year,d in row2.items():
    total = [sum(sign*d[x][j] for x,sign in
             [('HIST',1),('TP',-1),('NA',-1),('BOTH',1)]) for j in range(4)]
    assert sum(total[:3])-total[3] == {2023:D(0), 2024:D('-.003')}[year]
    assert abs(total[3]-D(str(result['CM2.1',year][0]))) <= D('.001')
    print('Regions',year,*total)
