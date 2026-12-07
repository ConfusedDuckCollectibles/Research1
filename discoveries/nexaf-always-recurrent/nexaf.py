"""Aggregate replay only; does not write or print participant records."""
import argparse
import hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.special import expit, logit, roots_hermitenorm

parser = argparse.ArgumentParser()
parser.add_argument("data", type=Path, help="Original Dataverse export")
args = parser.parse_args()
assert hashlib.md5(args.data.read_bytes()).hexdigest() == "8d71c72725fc1cf04622e94a1bcdc120"
d=pd.read_csv(args.data,sep="\t",dtype=str,encoding="utf-8-sig")
a,c,s="Rand_arm","Strat_senter","Strat_AF_type"
y="af_burden_percent_studyperiod"
for k in [a,c,s,y]:
    d[k]=pd.to_numeric(d[k].str.strip().str.replace(",",".",regex=False).replace(".",np.nan),errors="raise")
assert d[a].value_counts().to_dict()=={1:146,2:148}
assert d[y].between(0,100).all()
t=d[a].to_numpy()==2
v=d[y].to_numpy()
e,u=v[~t],v[t]
p1,p0=np.mean(e>0),np.mean(u>0)
print(f"Exercise/usual counts: {len(e)} {len(u)}; recurrence {sum(e>0)} {sum(u>0)}")
print(f"Raw burden: {e.mean():.6f} {u.mean():.6f}; gap {u.mean()-e.mean():.6f} pp")

# Reconstruct equal-design-level predictions in the open two-part notebook.
S=d[s].to_numpy()
C=d[c].to_numpy()
X=np.column_stack((np.ones(len(d)),t,C==2,C==3,S==7))
def logistic(X,z):
    beta=np.zeros(X.shape[1])
    for _ in range(60):
        mu=expit(X@beta)
        delta=np.linalg.solve((X.T*(mu*(1-mu)))@X,X.T@(z-mu))
        beta+=delta
        if abs(delta).max()<1e-11:return beta
    raise ArithmeticError("logistic IRLS did not converge")
z=v>0
B=logistic(X,z)
Xp=X[z]; response=logit(v[z]/100)
L=np.linalg.lstsq(Xp,response,rcond=None)[0]
res=response-Xp@L
sd=np.sqrt((res@res)/(len(res)-Xp.shape[1]))
predict=np.array([[1,0,1/3,1/3,.5],[1,1,1/3,1/3,.5]])
h,w=roots_hermitenorm(100)
p=expit(predict@B); loc=predict@L
est=p*(expit(loc[:,None]+sd*h)*w).sum(1)*100/np.sqrt(2*np.pi)
emp=p*expit(loc[:,None]+res).mean(1)*100
print("Two-part equal-level contrast, Gaussian/empirical residuals:",
      f"{est[1]-est[0]:.6f} {emp[1]-emp[0]:.6f} pp")

caps=np.array([1,2,5,10,20,40,60,100])
Y=np.minimum(v[:,None],caps)
strata=[np.flatnonzero((C==i)&(S==j)) for i in np.unique(C) for j in np.unique(S)]
strata=[idx for idx in strata if len(idx)]
strat_obs=np.zeros(len(caps))
samples=60000
null=np.zeros((samples,len(caps)))
rng=np.random.default_rng(751902)
for idx in strata:
    n0=int(t[idx].sum()); n1=len(idx)-n0
    assert min(n0,n1)>0
    weights=len(idx)/len(t)
    strat_obs+=weights*(Y[idx][t[idx]].mean(0)-Y[idx][~t[idx]].mean(0))
    # Exchangeability benchmark with observed arm counts fixed in each design stratum.
    for k in range(0,samples,4000):
        size=min(4000,samples-k)
        choices=np.argpartition(rng.random((size,len(idx))),n0-1,axis=1)[:,:n0]
        selected=Y[idx][choices].sum(1)
        null[k:k+size]+=weights*(selected/n0-(Y[idx].sum(0)-selected)/n1)
scale=null.std(0,ddof=1)
ts=np.abs(strat_obs/scale)
ma=np.abs(null/scale).max(1)
print("Cap / crude gap / stratum-weighted gap / two-sided permutation benchmark / maxT:")
for j,cap in enumerate(caps):
    p1j=(1+np.sum(np.abs(null[:,j])>=abs(strat_obs[j])-1e-12))/(samples+1)
    pj=(1+np.sum(ma>=ts[j]-1e-12))/(samples+1)
    print(f"{cap:3d} {u.clip(max=cap).mean()-e.clip(max=cap).mean():.6f} {strat_obs[j]:.6f} {p1j:.5f} {pj:.5f}")

def trim(a,m,upper):
    b=np.sort(a[a>0]);b=b[::-1] if upper else b
    k=min(int(m*len(a)),len(b))
    ksum=b[:k].sum()
    if k<len(b):ksum+=(m*len(a)-k)*b[k]
    return ksum/(m*len(a))

def bound(e,u,m):
    return (trim(u,m,False)-trim(e,m,True),trim(u,m,True)-trim(e,m,False))

def principal(e,u,dmax):
    p1,p0=np.mean(e>0),np.mean(u>0)
    # dmax caps the fraction that would recur only under exercise. In the
    # pooled replay the exercise recurrence rate is lower than control.
    m=max(p1+p0-1,min(p0,p1-dmax))
    return bound(e,u,m)

print("Maximum exercise-only recurrence / always-recurrent gap lower and upper (pp):")
for cap in [0,.01,.02,.03,.04,.05,.1,1.0]:
    lo,hi=principal(e,u,cap)
    print(f"{cap:.4f} {lo:.6f} {hi:.6f}")
root=brentq(lambda x:principal(e,u,x)[0],0,.1)
print(f"Plug-in sign reversal threshold {100*root:.6f}% of randomized population")
# Marginal plug-in sampling check, not a confidence set for principal bounds:
# if a resample violates the specified cap, count rather than project it.
for cap in [0,.02,.04]:
    lim=[]
    for j in range(6000):
        E=rng.choice(e,len(e));U=rng.choice(u,len(u))
        pE,pU=np.mean(E>0),np.mean(U>0)
        if pE-pU>cap+1e-12:continue
        lim.append(principal(E,U,cap)[0])
    print(f"Bootstrap cap {cap:0.2f}; compatible {len(lim)}/6000; compatible lower endpoints p2.5, p50, p97.5:",
          " ".join(f"{v:.5f}" for v in np.quantile(lim,[.025,.5,.975])))
