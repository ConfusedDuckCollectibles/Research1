"""Aggregate SIMPLAAFY age-interaction sensitivity, standard library only."""
from itertools import product
from math import log, exp, erfc, sqrt
from fractions import Fraction as F

# From eFigure 3 and the randomized totals in the primary article.
# (younger events, younger evaluated; older events, older evaluated; incomplete)
data=((7,229,34,367,28),(13,238,18,365,17),(8,216,12,382,15))
as_observed=tuple(row[:4] for row in data)
def completed(young, accrued=((0,0),(0,0),(0,0))):
    return tuple((y+ey,ny+u,o+eo,no+m-u)
        for (y,ny,o,no,m),u,(ey,eo) in zip(data,young,accrued))
def wald(rows):
    age=[log(F(o,no)/F(y,ny)) for y,ny,o,no in rows]
    var=[1/y-1/ny+1/o-1/no for y,ny,o,no in rows]
    x,y=age[1]-age[0],age[2]-age[0]
    a,b,c=var[1]+var[0],var[2]+var[0],var[0]
    q=(b*x*x-2*c*x*y+a*y*y)/(a*b-c*c)
    return (exp(-q/2),erfc(abs(x/sqrt(a))/sqrt(2)),erfc(abs(y/sqrt(b))/sqrt(2)),c/sqrt(a*b))

def logistic_lrt(rows):
    # An independent test on the odds scale; intercepts vary by arm,
    # the null constrains the old-vs-young odds ratio to be shared.
    def sigmoid(x): return 1/(1+exp(-x))
    def solve(fn,lo=-24.,hi=24.):
        for _ in range(70):
            mid=(lo+hi)/2
            if fn(mid)>0:hi=mid
            else:lo=mid
        return (lo+hi)/2
    def fit(theta,row):
        y,ny,o,no=row
        a=solve(lambda u:ny*sigmoid(u)+no*sigmoid(u+theta)-y-o)
        return sigmoid(a),sigmoid(a+theta)
    t=solve(lambda v:sum(no*fit(v,row)[1]-o for row in rows for _,_,o,no in (row,)))
    def lk(k,n,p):return k*log(p)+(n-k)*log(1-p)
    q=0
    for y,ny,o,no in rows:
        py,po=fit(t,(y,ny,o,no))
        q+=2*(lk(y,ny,y/ny)+lk(o,no,o/no)-lk(y,ny,py)-lk(o,no,po))
    return exp(-q/2)

def exact_older_range(i):
    def all_old_risks(row):
        _,_,o,no,m=row
        return [F(o+k,no+t) for t in range(m+1) for k in range(t+1)]
    d,a=all_old_risks(data[0]),all_old_risks(data[i])
    return min(a)-max(d),max(a)-min(d)

# Armwise locations of observed ends of follow-up. Endpoint: composite minus
# major-bleeding-only = union of all-cause death, any stroke, embolism (none).
# Sum of the two age-specific nonbleeding counts is bounded by death/stroke union;
# account for both bleeding overlap and the number of all bleeds per age.
components=((13,6,27,(16,60)),(13,4,16,(18,26)),(8,4,10,(9,24)))
def union_options(i):
    y,_,o,_,_=data[i]
    d,s,b,allbleeds=components[i]
    lo,hi=max(d,s),d+s
    result=set()
    for ny,no in product(range(y+1),range(o+1)):
        if not lo<=ny+no<=hi:continue
        for by in range(b+1):
            bo=b-by
            if y-ny<=by<=min(y,allbleeds[0]) and o-no<=bo<=min(o,allbleeds[1]):
                result.add((ny,no))
    return sorted(result)
def differential_point(i,c,m):
    # Age interaction on absolute benefit (DAPT minus alternative).
    _,yd,_,od,_=data[0]; _,ym,_,om,_=data[i]
    cy,co=c; my,mo=m
    return F(co,od)-F(mo,om)-F(cy,yd)+F(my,ym)

if __name__=='__main__':
    print('Observed omnibus RR scale, pairwise NOAC and aspirin, correlation:',wald(as_observed))
    print('Observed independent odds-scale omnibus:',logistic_lrt(as_observed))
    all_zero=[(wald(completed(u))[0],u) for u in product(*(range(a[4]+1) for a in data))]
    print('No-event completions:',len(all_zero),'Wald range:',min(all_zero),max(all_zero))
    for e in range(3):
        rr=completed((11,7,5),((e,0),(0,0),(0,0)))
        print('Proportionate age allocation, additional younger DAPT events',e,wald(rr),logistic_lrt(rr))
    for i in (1,2):
        lo,hi=exact_older_range(i)
        print('Older point difference, percentage points',i,float(100*lo),float(100*hi))
        aa,bb=union_options(0),union_options(i)
        ext=[(differential_point(i,c,m),c,m) for c,m in product(aa,bb)]
        print('Nonbleeding-only older-minus-younger difference bounds',i,min(ext),max(ext))
        print('Witness configurations (young,old) at extrema, DAPT and alternative')
        assert min(ext)[0]<0<max(ext)[0]
    assert exact_older_range(2)[1]<-F(18,1000)
    assert exact_older_range(1)[1]>0

def exact_logistic_null(rows):
    """Condition on each arm's total cases and the number of older cases."""
    from math import comb
    n_old_cases=sum(row[2] for row in rows)
    opts=[]
    for y,ny,o,no in rows:
        total=y+o
        opts.append({j:comb(no,j)*comb(ny,total-j)
                     for j in range(max(0,total-ny),min(no,total)+1)})
    w_obs=1
    for row,w in zip(rows,opts):w_obs*=w[row[2]]
    z=tail=0
    for i,j in product(opts[0],opts[1]):
        k=n_old_cases-i-j
        if k not in opts[2]:continue
        w=opts[0][i]*opts[1][j]*opts[2][k]
        z+=w
        if w<=w_obs:tail+=w
    return F(tail,z)

if __name__=='__main__':
    print('Exact conditional age-by-arm test observed:',float(exact_logistic_null(as_observed)))
    for e in range(3):
        rr=completed((11,7,5),((e,0),(0,0),(0,0)))
        print('Exact conditional age test at added events:',e,float(exact_logistic_null(rr)))
