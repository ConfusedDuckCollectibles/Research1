"""Tsuchida et al. Table S1: experimental (not real-world) factorial decomposition."""
from csv import DictReader
from decimal import Decimal as D
from math import sqrt
from pathlib import Path
from scipy.stats import t
def rad(s):
    """Half-step for a printed decimal, retaining trailing zeros."""
    return D('.5')*D(10)**D(s).as_tuple().exponent
def audit(row):
    m,y=row['model'],row['year']
    H,P,A,B=[D(row[k+'_mean']) for k in 'HPAB']
    a,p=A-H,P-H
    ap,pa=B-P,B-A
    I=B-P-A+H
    ashare,pshare=(a+ap)/2,(p+pa)/2
    assert ashare+pshare==B-H and ashare-pshare==A-P==ap-pa
    print(m,y,'Atlantic alone',a,'Pacific alone',p,'Atlantic second',ap,'Pacific second',pa)
    print('interaction',I,'Atlantic symmetric',ashare,'Pacific symmetric',pshare,
          'Atlantic share',f'{100*float(ashare/(B-H)):.2f}%','same-background gap A−P',A-P)
    if y=='2024' and m=='MIROC6':
        print('Atlantic/Pacific ratio mixing orders',round(float(ap/p),6),
              'matching both alone',round(float(a/p),6),'matching both second',round(float(ap/pa),6),
              'symmetric',round(float(ashare/pshare),6))
    sign=1 if A>P else -1
    gap=abs(A-P)
    gap_min=float(gap-rad(row['A_mean'])-rad(row['P_mean']))
    ss=[float(D(row[k+'_sd'])+rad(row[k+'_sd']))/sqrt(int(row[k+'_n'])) for k in 'AP']
    deg=min(int(row[k+'_n'])-1 for k in 'AP')
    bound=gap_min-float(t.ppf(.975,deg))*sum(ss)
    pmax=2*float(t.sf(gap_min/sqrt(sum(x*x for x in ss)),deg))
    # The two-sided Welch degrees of freedom cannot be below min(nA-1,nP-1).
    # Each printed spread was inflated by half its last displayed unit.
    print('rounding-safe gap lower (90% two-sided via marginal 95% intervals; no cross-run independence)',
          round(bound,6),'direction',sign)
    print('independent-ensembles conservative two-sided p upper',round(pmax,6),
          'Bonferroni 4 upper',round(min(1,4*pmax),6))
    return sign,bound,pmax
if __name__=='__main__':
    with Path(__file__).with_name('means.csv').open() as f:
        d={ (r['model'],r['year']):audit(r) for r in DictReader(f)}
    assert d[('CM2.1','2023')][0]==1 and d[('MIROC6','2024')][0]==-1
    for k in [('CM2.1','2023'),('MIROC6','2024')]:
        assert d[k][1]>0 and 4*d[k][2]<.05
