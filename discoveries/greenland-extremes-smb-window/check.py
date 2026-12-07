"""Independent exact-rational replay of OLS shares and point separation."""
from fractions import Fraction as F
import csv,sys
from decimal import Decimal
with open(sys.argv[1],newline='') as h:
    Z=[tuple(F(Decimal(s)) for s in r) for r in list(csv.reader(h))[1:]]
assert [r[0] for r in Z]==list(range(1979,2024))
def num(y,z):
    n=len(y)
    return n*sum(i*v for i,v in zip(y,z))-sum(y)*sum(z)
def share(R):
    a,b,c,d,e,n,m=map(list,zip(*R))
    events=[u+v+w for u,v,w in zip(b,c,d)]
    return num(a,events)/num(a,e)
r=share(Z)
assert abs(r-F(5898922128861994,10**16))<F(1,10**13)
scored=[(share(Z+[(F(2024),*row[1:])]),int(row[0])) for row in Z]
assert min(scored)[1]==2003 and max(scored)[1]==1983
for cut in (10,15):
    for k, j in (('wet',5),('dry',6)):
        f=lambda r:r[1]+r[2] if k=='wet' else r[3]
        seg=Z[:cut],Z[-cut:]
        rate=[sum(map(f,g))/sum(r[j] for r in g) for g in seg]
        freq=[sum(r[j] for r in g)/cut for g in seg]
        dF=(freq[1]-freq[0])*sum(rate)/2
        dR=(rate[1]-rate[0])*sum(freq)/2
        direct=(sum(map(f,seg[1]))-sum(map(f,seg[0])))/cut
        assert direct==dF+dR
        print(k,cut,'exact component share from per-event change',float(dR/direct))
print('Exact trend share',float(r))
print('Historical paired 2024 bounds',float(min(scored)[0]),float(max(scored)[0]))
