"""Independent decimal aggregation from the extracted event table."""
import csv
from decimal import Decimal as D
from collections import defaultdict
from itertools import combinations
events=defaultdict(list)
for row in csv.DictReader(open('events.csv')):
    y=int(row['yr'])
    events[int(y>2000),row['hemi'],row['month']].append((y,D(row['d0']),D(row['d14'])))
annual=defaultdict(lambda:[D(0),D(0)])
for group in events.values():
    if len(group)<10:
        continue
    for y,d0,d14 in group:
        if d14.is_finite():
            annual[y][0]+=d14
        if d0.is_finite() and d14.is_finite():
            annual[y][1]+=d14-d0
old=list(range(1982,1992)); new=list(range(2010,2020))
targets=(('21.05712168','6.07657181'),('26.27086068','16.80399124'))
for years,target in zip((old,new),targets):
    change=[sum(annual[y][i] for y in years) for i in (0,1)]
    print(years[0],change)
    assert all(abs(x-D(t))<D('0.000001') for x,t in zip(change,target))
# Exact permutation of whole annual totals as an exchangeability sensitivity,
# not a stationary-time-series test or a causal analysis.
v=[annual[y][0] for y in old+new]; total=sum(v)
threshold=sum(v[10:])-sum(v[:10])
hits=0; n=0
for idx in combinations(range(20),10):
    s=sum(v[i] for i in idx)
    hits+=abs(2*s-total)>=threshold
    n+=1
print('Two-sided exchangeability sensitivity:',hits,n,hits/n)
