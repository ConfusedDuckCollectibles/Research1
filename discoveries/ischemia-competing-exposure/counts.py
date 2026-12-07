"""Sharp recoding sensitivity for observed aggregate death counts, not risks.
Sources: ISCHEMIA-EXTEND, JAMA 10.1001/jama.2026.20375, supp3 eTables 1,2,9.
"""
from fractions import Fraction as F
from itertools import product
nI,nC=2588,2591
dead=(518,553)
cv=(263,311)
other=(193,166)
uncertain=((45,53),(17,23))
assert tuple(cv[i]+other[i]+sum(v[i] for v in uncertain) for i in (0,1))==dead
assert tuple(cv[i]+uncertain[0][i] for i in (0,1))==(308,364)
assert tuple(other[i]+uncertain[0][i] for i in (0,1))==(238,219)
delta=lambda i,c: F(i,nI)-F(c,nC)
pct=lambda x: float(100*x)
nU,nV=map(sum,zip(*uncertain))
mincv=delta(cv[0],cv[1]+nV)
maxcv=delta(cv[0]+nU,cv[1])
mino=delta(other[0],other[1]+nV)
maxo=delta(other[0]+nU,other[1])
print('Sharp arbitrary relabeling in percentage points:',*[round(pct(x),6) for x in (mincv,maxcv,mino,maxo)])
z0=delta(*dead)
assert mincv+maxo==maxcv+mino==z0
# Under equal within-type probabilities in the two arms, plus allowing
# independent unknown vs inaccessible probabilities, all cases are in a box.
commons=[delta(cv[0]+a*45+b*17,cv[1]+a*53+b*23) for a,b in product((0,1),repeat=2)]
assert max(commons)<0 and min(z0-c for c in commons)>0
print('Common fractions: CV and non-CV',*(round(pct(x),6) for x in (min(commons),max(commons),z0-max(commons),z0-min(commons))))
# Continuous tipping in expected attribution when both type-specific arm
# attribution gaps are bounded by d. Extremal probabilities are feasible.
tip_cv=-delta(*cv)/F(nU,nI)
tip_o=delta(other[0]+nU,other[1]+nV)/F(nU,nI)
assert 0<tip_o<tip_cv<1
print('Continuous tipping percent attribution gap:',pct(tip_cv),pct(tip_o))
# Enumerate INTEGER completions as a check. Gather exact minimum max gap
# among type-specific assignments for each combined arm total.
best={}
for x,y in product(range(46),range(54)):
    a=F(abs(53*x-45*y),45*53)
    for u,v in product(range(18),range(24)):
        b=F(abs(23*u-17*v),17*23)
        m=max(a,b)
        key=x+u,y+v
        if key not in best or m<best[key][0]:
            best[key]=(m,(x,y,u,v))
cvtip=min(row for (x,y),row in best.items() if delta(cv[0]+x,cv[1]+y)>=0)
otip=min(row for (x,y),row in best.items() if delta(other[0]+nU-x,other[1]+nV-y)<=0)
print('Integer allocation CV tipping:',pct(cvtip[0]),cvtip[1])
print('Integer allocation non-CV tipping:',pct(otip[0]),otip[1])
for z,key in [(cvtip,'CV'),(otip,'other')]:
    _,(x,y,u,v)=z
    vcv=delta(cv[0]+x+u,cv[1]+y+v)
    vn=z0-vcv
    print('Witness',key,pct(vcv),pct(vn))
