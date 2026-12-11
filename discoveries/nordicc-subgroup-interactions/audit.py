"""Aggregate-only NordICC subgroup audit; Python 3.11+ standard library."""
import re
from math import sqrt,log,log1p,exp,expm1,erfc,prod
from pathlib import Path

def test(delta,variance):
    se=sqrt(variance)
    return erfc(abs(delta)/se/sqrt(2)),se
def crude(k,n):
    a,b=k; c,d=n
    return log((a/c)/(b/d)), 1/a-1/c+1/b-1/d
def published_ci(rr,lo,hi):
    return log(rr), ((log(hi)-log(lo))/(2*1.95996398454))**2

def read_figure(text):
    a=text[text.find('A Proximal colon'):]
    lines=a.splitlines()
    rows=[]
    for i,l in enumerate(lines):
        match=re.match(r'^\s*(?:No-screening|Screening) group\s+(.+)',l)
        if not match:continue
        n=[int(q.replace(' ','')) for q in re.findall(r'\b(?:\d{1,2} \d{3}|\d{4,5})\b',match.group(1))][:14]
        c=[int(q.replace(' ','')) for q in re.findall(r'\(([\d ]+)\)',lines[i+1])]
        if len(n)==len(c)==14:
            rows.append((n,c))
            if len(rows)==8:break
    assert len(rows)==8
    return rows

def bounded_group(N,C, published=None):
    # Annual event counts known from consecutive risk sets and interval censor totals.
    D=[N[i-1]-N[i]-C[i] for i in range(1,len(N))]
    assert min(D)>=0
    def risk_var(r):
        h=-sum(log1p(-d/ri) for d,ri in zip(D,r))
        risk=-expm1(-h)
        V=sum(d/(ri*(ri-d)) for d,ri in zip(D,r))
        return risk,V
    lo,vl=risk_var(N[:-1])
    hi,vh=risk_var([n-c for n,c in zip(N[:-1],C[1:])])
    mi=risk_var([n-c/2 for n,c in zip(N[:-1],C[1:])])
    assert 0<lo<=mi[0]<=hi<1
    assert 0<vl<=mi[1]<=vh
    # A conservative enclosure, allowing any order within each annual interval.
    if published is None:
        rlo,rhi=lo,hi
    else:
        rlo,rhi=max(lo,published-.00005),min(hi,published+.00005)
        assert rlo<=rhi
    lv=(((1-rhi)/rhi)**2*vl,((1-rlo)/rlo)**2*vh)
    mid=mi[0];logvm=((1-mid)/mid)**2*mi[1]
    return sum(D),(rlo,rhi),lv,(mid,logvm),D

def subtract(a,b):return a[0]-b[1],a[1]-b[0]
def add(a,b):return a[0]+b[0],a[1]+b[1]
def logrr(r1,r0):return subtract(tuple(map(log,r1)),tuple(map(log,r0)))
def eval_contrast(e1,e0,v1,v0):
    lo,hi=subtract(e1,e0);v=add(v1,v0)
    top=max(abs(lo),abs(hi))
    low=0 if lo<=0<=hi else min(abs(lo),abs(hi))
    return erfc(top/sqrt(2*v[0])),erfc(low/sqrt(2*v[1])),tuple(map(exp,(lo,hi)))

names=['proximal','distal','female','male']
events=[129,283,224,563,161,371,214,541]
risks=[.0051,.0056,.0087,.0111,.0124,.0143,.0169,.0219]
data=read_figure(Path('main.txt').read_text())
calc=[bounded_group(*row) for row in data]
assert [e[0] for e in calc]==events
for i,(k,r,v,mid,D) in enumerate(calc):
    # Values are printed to two decimal places in percent, so allow one half-unit.
    assert r[0]-.00005<=risks[i]<=r[1]+.00005
    print(names[i//2],['invitation','control'][i%2],k,'bounds %',*(round(100*x,6) for x in r),'midpoint %',round(100*mid[0],6),'annual events',D)

cr=[];pub=[];approx=[];br=[]
for j,ci in enumerate([(.91,.71,1.09),(.79,.65,.89),(.87,.70,1.02),(.77,.64,.88)]):
    n=2*j
    cr.append(crude(events[n:n+2],[data[i][0][0] for i in (n,n+1)]))
    pub.append(published_ci(*ci))
    a,b=calc[n:n+2]
    br.append((logrr(a[1],b[1]),add(a[2],b[2])))
    approx.append((log(a[3][0]/b[3][0]),a[3][1]+b[3][1]))

def compare(label,x,y,names):
    d,va=x[0]-y[0],x[1]+y[1]
    p,se=test(d,va)
    print(label,names,'ratio of RRs',round(exp(d),6),'CI',tuple(round(exp(d+t*se),6) for t in (-1.96,1.96)),'p',round(p,6))
    return p
for lab,t in [('raw risk',cr),('published CI variance approximation',pub),('grouped KM/Greenwood',approx)]:
    compare(lab,t[3],t[2],'male vs female')
    compare(lab,t[1],t[0],'distal vs proximal (zero covariance diagnostic)')
out=eval_contrast(br[3][0],br[2][0],br[3][1],br[2][1])
print('sex grouped-KM/Greenwood Wald envelope over within-year order',out)
assert out[0]>.04
strict=[bounded_group(*row,risks[i]) for i,row in enumerate(data)]
separately=[]
for j in (2,3):
    a,b=strict[2*j:2*j+2]
    separately.append((logrr(a[1],b[1]),add(a[2],b[2])))
tight=eval_contrast(separately[1][0],separately[0][0],separately[1][1],separately[0][1])
print('sex envelope also enforcing reported final risks',tight)
assert tight[0]>.2
# Required correlation of the two location log-RR estimates for the given ratio and p.
d=log(.79/.91)
z=3.890591886413094 # two-sided standard normal cutoff for p=.0001
Va,Vb=pub[0][1],pub[1][1]
rho=(Va+Vb-(d/z)**2)/(2*sqrt(Va*Vb))
print('approx positive correlation needed for location p=.0001',rho)
