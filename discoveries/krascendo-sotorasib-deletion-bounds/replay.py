from math import log1p, ceil, exp, log
from fractions import Fraction as F
from itertools import product, combinations

def exponent(r,k):
    return log1p(-1/(r-k))/log1p(-1/r)

def lower(r,hi,end,k):
    a=[exponent(x+1,k) for x in r]
    return exp(a[-1]*log(end)+sum((v-w)*log(s) for v,w,s in zip(a,a[1:],hi)))

def upper(s,r,k,n,p=None):
    if p is None:
        return s*(1+k/r)
    sp,rp=p
    return max(s*sp**(a-1)*(1+j/rp)**a*(1+(k-j)/r)
               for j in range(k+1) for a in (exponent(n,k-j),))

def floor(r,lo,hi):
    return ceil(F(r)*F(str(lo))/F(str(hi)))

for key, rs, tlo, thi, clo, chi, rctrl, pc in [
    ('OS',[160,142,120,95],[.93,.84,.72,.6705],[.985,.905,.800,.715],.4915,.56,65,None),
    ('PFS',[142,108,80,53],[.81,.63,.49,.4385],[.88,.705,.55,.46],.2395,.28,26,(.51,floor(73,.45,.51))),
]:
    r=[floor(*row) for row in zip(rs,tlo,thi)]
    ct=floor(rctrl,clo,chi)
    l=lower(r,thi[:-1],tlo[-1],14)
    u=upper(clo+.001,ct,15,171,pc)
    print(key,r,ct,pc,'lower=',l,'upper=',u,'min. difference=',l-u)

def km(bits,i,j,removed=()):
    survivors=[k for k in range(len(bits)) if k not in removed]
    s=F(1)
    for idx,k in enumerate(survivors):
        if i<=k<j and bits[k]:
            s*=F(len(survivors)-idx-1,len(survivors)-idx)
    return s
count=0
for n in range(5,10):
    mid,h=2,n-2
    for prefix in product((0,1),repeat=h):
        bits=prefix+(0,0)
        sm,sh=km(bits,0,mid),km(bits,0,h)
        for m in range(3):
            if n-h<=m:continue
            lo=lower([n-mid,n-h],[float(sm)],float(sh),m)
            hi=upper(float(sh),n-h,m,n,(float(sm),n-mid))
            for removed in combinations(range(n),m):
                got=km(bits,0,h,removed)
                assert lo-1e-12<=got<=hi+1e-12,(n,bits,removed,lo,got,hi)
                count+=1
print('Synthetic exact ordered-event/censor deletion checks:',count)

def mult_upper(ends,starts,bands,end,k):
    def compositions(k,n):
        if n==1:
            yield (k,)
        else:
            for i in range(k+1):
                for x in compositions(k-i,n-1): yield (i,)+x
    best=(-1,None)
    for d in compositions(k,len(starts)+1):
        powers=[exponent(R,sum(d[i+1:])) for i,R in enumerate(starts)]
        z=end**powers[-1]
        for i,(lo,hi) in enumerate(bands):
            a=powers[i]-powers[i+1]
            z*= (hi if a>=0 else lo)**a
        for di,r,a in zip(d,ends,powers): z*=(1+di/r)**a
        if z>best[0]: best=z,d
    return best

for name,starts,rs,los,his,end in [
    ('PFS',[171,116,73,54],[116,73,54,26],[.67,.45,.345,.2395],[.74,.51,.40,.28],.2405),
    ('OS',[171,159,128,94],[159,128,94,65],[.93,.77,.57,.4915],[.97,.82,.64,.56],.4925)]:
    ends=[floor(*row) for row in zip(rs,los,his)]
    print(name,'multi',ends,mult_upper(ends,starts,list(zip(los,his))[:-1],end,15))

# Independent direct product over tied integer risk sets.
def grouped_km(rows, horizon):
    n=len(rows)
    s=F(1)
    for t in range(horizon+1):
        group=[e for time,e in rows if time==t]
        if group:
            s*=F(n-sum(group),n)
            n-=len(group)
    return s

checked=0
for labels in product((0,1),repeat=6):
    rows=tuple(zip((0,0,1,1,2,2,4,4,4),labels+(0,0,0)))
    s=[grouped_km(rows,t) for t in range(3)]
    # Post-all-removal risk is a legitimate, conservative floor.
    mins=[7,5,3]
    starts=[9,7,5]
    for m in (1,2):
        l=lower(mins,list(map(float,s[:-1])),float(s[-1]),m)
        u,_=mult_upper(mins,starts,[(float(v),float(v)) for v in s[:-1]],float(s[-1]),m)
        for drop in combinations(range(9),m):
            got=grouped_km([r for i,r in enumerate(rows) if i not in drop],2)
            assert l-1e-12<=got<=u+1e-12,(labels,drop,l,got,u)
            checked+=1
print('Synthetic exact tied-event/censor deletion checks:',checked)
