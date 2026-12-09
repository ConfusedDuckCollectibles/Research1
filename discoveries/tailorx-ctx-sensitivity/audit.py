"""Aggregate TAILORx CTX sensitivity analysis, not an ITT reconstruction."""
import numpy as np
# S5: (ET n, CET n), then 5-year DFI (estimate, CI low, CI high) per arm.
S5={
    ('young','low'): ((671,590),((.965,.947,.977),(.973,.955,.983))),
    ('young','high'):((116,98), ((.860,.779,.913),(.966,.897,.989))),
    ('older','low'): ((1536,1240),((.984,.976,.989),(.980,.971,.986))),
    ('older','high'):((141,123),((.924,.864,.959),(.941,.880,.971))),
}
def g(p):return np.log(-np.log(p))
def ginv(x):return np.exp(-np.exp(x))
def ge(row):
    value,lo,hi=row
    return g(value),(g(lo)-g(hi))/3.919927969
def fmt(x):return f'{100*x:.3f}'
def contrast(d,a):
    return d[(a,'high')]-d[(a,'low')]
def draw(estimate,se,rng,n):
    return ginv(rng.normal(estimate,se,n))
N={a:sum(sum(S5[a,b][0]) for b in ('low','high')) for a in ('young','older')}
weight=N['young']/sum(N.values())
D={};V={};G={}
for k,(Ns,out) in S5.items():
    ET,CET=out
    D[k]=CET[0]-ET[0]
    G[k]=[ge(x) for x in out]
    V[k]=sum((p*np.log(p)*se)**2 for (p,_,_),(_,se) in zip(out,G[k]))
assert sum(S5[a,'low'][0][0] for a in N)==2207
assert sum(S5[a,'high'][0][1] for a in N)==221
assert N=={'young':1475,'older':3040}
print('Correct age shares low and high:',fmt(1261/4037),fmt(214/478))
print('Common fraction aged <=50:',fmt(weight))
print('Raw within-group absolute differences:', {k:fmt(v) for k,v in D.items()})
w={(a,b):(weight if a=='young' else 1-weight) for a,b in S5}
std={b: sum(w[a,b]*D[a,b] for a in N) for b in ('low','high')}
x=std['high']-std['low']
assert np.isclose(x,weight*contrast(D,'young')+(1-weight)*contrast(D,'older'))
se=np.sqrt(sum(w[k]**2*V[k] for k in S5))
rng=np.random.default_rng(27183);boot=0.
for (a,b),p in G.items():
    ba=draw(*p[1],rng,300000)-draw(*p[0],rng,300000)
    boot+=(1 if b=='high' else -1)*w[a,b]*ba
print('Age-standardized low, high and difference-in-differences (pp):',fmt(std['low']),fmt(std['high']),fmt(x))
print('Approx fixed-weight Greenwood delta 95% (pp):',*[fmt(y) for y in (x-1.96*se,x+1.96*se)])
print('Independent log-log sampling sensitivity 95% (pp):',*[fmt(y) for y in np.quantile(boot,[.025,.975])])
lo_s=[];hi_s=[]
for b in ('low','high'):
  low=[S5[a,b][1][1][1]-S5[a,b][1][0][2] for a in N]
  high=[S5[a,b][1][1][2]-S5[a,b][1][0][1] for a in N]
  lo_s.append(np.dot([weight,1-weight],low))
  hi_s.append(np.dot([weight,1-weight],high))
print('Sum of conservative marginal CI endpoints, not a calibrated contrast CI:',fmt(lo_s[1]-hi_s[0]),fmt(hi_s[1]-lo_s[0]))
nB,nC=257,221; rB,rC=.104,.048
# Exclusion counts are across all trial arms. Let the user choose how many
# are score-eligible and CTX-high; neither the score nor outcomes are public.
def combined(n,r,m,q): return (n*r+m*q)/(n+m)
def need(mB,mC,qB):
    return ((nC+mC)*combined(nB,rB,mB,qB)-nC*rC)/mC
for mB,mC in ((0,10),(8,25),(15,53),(28,99),(42,149),(141,496)):
  for qB in (0,.104,.20):
    ans=need(mB,mC,qB)
    assert np.isclose(combined(nC,rC,mC,ans),combined(nB,rB,mB,qB))
    print(f'ET restored n={mB}, CET restored n={mC}, ET risk={fmt(qB)}%; CET risk to tip={fmt(ans)}%')
print('At 15/53 restored, delivered-arm ET-like omitted risks leave:',
      fmt(combined(nB,rB,15,.104)-combined(nC,rC,53,.104)),'pp')
