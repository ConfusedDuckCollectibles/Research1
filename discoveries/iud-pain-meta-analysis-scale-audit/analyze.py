"""Bounded-score and small-study sensitivity audit of the published IUD analysis."""
from pathlib import Path
import math
import numpy as np
from openpyxl import load_workbook
from scipy.optimize import minimize_scalar
from scipy.stats import norm,t,binomtest

stages=("Tenaculum placement","Uterine sounding","IUD insertion","Afterwards")
def read(path):
    W=load_workbook(path,data_only=True,read_only=True)
    S=list(W.worksheets[0].values)
    H={row[0].replace(" et al,",""): (row[3],row[4]) for row in S[1:] if row[0]}
    rows={k:{} for k in stages}
    for row in list(W.worksheets[1].values)[1:]:
        name,scale,step,arm,mu,sd,med,lo,hi,q1,q3,mn,mx,*_=row
        if step not in stages or (step=="Tenaculum placement" and name=="Mody 2018"):continue
        blocked=arm=="Paracervical block"
        n=H[name][0 if blocked else 1]
        if name=="Akers 2017":
            assert med is not None and lo is not None and hi is not None
            mu=med;sd=math.sqrt(n)*(hi-lo)/(2*1.96)
        if mu is None:
            assert med is not None and (q1 is not None or mn is not None)
            if q1 is not None:
                w=.7+.39/n
                mu=w*(q1+q3)/2+(1-w)*med
                sd=(q3-q1)/(2*norm.ppf((.75*n-.125)/(n+.25)))
            else:
                w=4/(4+n**.75)
                mu=w*(mn+mx)/2+(1-w)*med
                sd=(mx-mn)/(2*norm.ppf((n-.375)/(n+.25)))
        assert isinstance(sd,(int,float))
        div=10 if scale=="0-100" else 1
        rows[step].setdefault(name,{})[blocked]=(n,mu/div,sd/div,None if mn is None else mn/div,
                                               None if mx is None else mx/div,arm)
    assert [len(a) for a in rows.values()]==[6,3,8,6]
    return rows

def moments(rows):
    print("Scale audit: mean used for pooling, used SD, scale-only maximum, and sharper maximum at that mean")
    flags=[]
    for stage,D in rows.items():
        for name,B in D.items():
            for a,(n,mu,sd,mn,mx,arm) in B.items():
                max_sd=math.sqrt(mu*(10-mu)*n/(n-1))
                scale_only=5*math.sqrt(n/(n-1))
                if sd>max_sd:
                    assert sd>scale_only
                    print(stage,name,arm,f"n={n}, mean proxy={mu:.3f}, used SD={sd:.3f}, scale-only max SD={scale_only:.3f}, max at proxy={max_sd:.3f}")
                    flags.append((stage,name,arm))
                if mn is not None and mx is not None and mx>mn:
                    # Necessary floor if minimum and maximum printed values are literal.
                    # All other n-2 scores sum to n*mean-min-max. Their range-restricted
                    # variance is minimized at their common mean by Jensen's inequality.
                    u=((mu-mn)**2+(mu-mx)**2+(2*mu-mn-mx)**2/(n-2))/(n-1)
                    lower=math.sqrt(u)
                    if sd<lower:
                        print(stage,name,arm,f"range {mn}..{mx}, used SD={sd:.3f}, min SD={lower:.3f} (literal range)")
    assert len(flags)==3
    insert=rows["IUD insertion"]["Akers 2017"]
    def medonly(n,m):
        j=n//2+1
        return j*m/n,(j*m+(n-j)*10)/n
    low,high=medonly(insert[True][0],insert[True][1]);cl,ch=medonly(insert[False][0],insert[False][1])
    print(f"From medians alone (not using intervals or other data), insertion mean difference could range from {low-ch:+.3f} to {high-cl:+.3f}.")
    print()

def model(studies):
    y=np.array([B[True][1]-B[False][1] for B in studies.values()])
    v=np.array([sum(z[2]**2/z[0] for z in B.values()) for B in studies.values()])
    k=len(y)
    def quantities(tau):
        w=1/(v+tau)
        m=w@y/sum(w)
        Q=w@((y-m)**2)
        return m,Q,sum(w)
    def loss(tau):
        m,Q,W=quantities(tau)
        return .5*(np.sum(np.log(v+tau))+math.log(W)+Q)
    tau=minimize_scalar(loss,bounds=(0,40),method="bounded",options={"xatol":1.e-12}).x
    tau=0. if loss(0)<loss(tau) else tau
    m,Q,W=quantities(tau)
    z=norm.ppf(.975)*math.sqrt(1/W)
    hh=t.ppf(.975,k-1)*math.sqrt(max(1,Q/(k-1))/W)
    pp=t.ppf(.975,k-2)*math.sqrt(tau+max(1,Q/(k-1))/W) if k>2 else float('nan')
    # Stationary point cross-check. REML's derivative has a zero at interior minima.
    if tau>1e-7:
        w=1/(v+tau)
        deriv=.5*(W-np.sum(w*w)/W-np.sum((w*(y-m))**2))
        assert abs(deriv)<2e-5,(y,v,tau,deriv)
    return k,m,tau,(m-z,m+z),(m-hh,m+hh),(m-pp,m+pp)

def show(rows):
    for stage,D in rows.items():
        print(stage)
        for name,B in D.items():
            v=sum(z[2]**2/z[0] for z in B.values())
            print(f" {name:<11} MD={B[True][1]-B[False][1]:+.4f} SE={v**.5:.4f}")
        variants={
            "reported input":D,
            "omit Akers":{k:v for k,v in D.items() if k!="Akers 2017"},
            "omit Akers and Dogan post":{k:v for k,v in D.items() if k!="Akers 2017" and not(stage=="Afterwards" and k=="Dogan 2017")},
            "sham/placebo only, omit Akers":{k:v for k,v in D.items() if k!="Akers 2017" and v[False][5] in ("Sham block","Placebo")}
        }
        prev=None
        for c,X in variants.items():
            if len(X)<2 or X==prev:continue
            prev=X
            k,m,tau,ci,hk,pr=model(X)
            fmt=lambda xx:",".join(f"{q:+.3f}" for q in xx)
            print(f" {c:30} k={k}: MD={m:+.3f} tau2={tau:.4f} Wald [{fmt(ci)}] mHK [{fmt(hk)}] new-study [{fmt(pr)}]")
        X=variants["omit Akers"]
        if len(X)>2:
            loo=[model({k:v for k,v in X.items() if k!=omit}) for omit in X]
            print(" Omit Akers plus leave-one-out sensitivity: mean range "+
                  ", ".join(f"{m:+.3f}" for m in (min(o[1] for o in loo),max(o[1] for o in loo)))+
                  f"; largest mHK upper endpoint {max(o[4][1] for o in loo):+.3f}")
        if stage=="IUD insertion":
            nminus=sum(v[True][1]<v[False][1] for v in X.values())
            print(f" Omit Akers, effect directions {nminus}/{len(X)} favor intervention; sign test {binomtest(nminus,len(X)).pvalue:.5f}.")
        print()

if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument("workbook",type=Path)
    a=p.parse_args()
    D=read(a.workbook)
    moments(D)
    show(D)
