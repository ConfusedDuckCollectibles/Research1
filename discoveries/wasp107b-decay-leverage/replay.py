#!/usr/bin/env python3
"""Reproduce the WASP-107 b timing and orbital-energy checks (stdlib only)."""
import csv
from decimal import Decimal as D
from hashlib import sha256
from math import log, pi, sqrt
from pathlib import Path
import sys

P, Y, E0 = D("5.72148766"), D("365.25"), D("2457584.329897")
DATA_SHA = "f0fce3f322b1a24d1a75ea1c696b2fa35c00dad521d1fc9fcc5e5cf88529cef2"

def solve(a,b):
    n=len(b)
    m=[[*v,r] for v,r in zip(a,b)]
    for k in range(n):
        j=max(range(k,n),key=lambda i:abs(m[i][k]))
        m[k],m[j]=m[j],m[k]
        v=m[k][k]
        m[k]=[e/v for e in m[k]]
        for j in range(n):
            if j==k:continue
            u=m[j][k]
            m[j]=[v-u*w for v,w in zip(m[j],m[k])]
    return [v[-1] for v in m]

def fit(data,quadratic,jitter=0,only_jwst=False):
    rows=[]
    for row in data:
        t,sd,label=(D(row["T_mid"]),D(row["Uncertainty"]),row["Label"])
        n=round((t-E0)/P)
        d=(t-E0-P*n)*86400
        u=D(n-250)*P/Y
        v=[D(1),u]
        if quadratic:v.append(u*u*Y/(2000*P))
        s=D(str(jitter)) if not only_jwst or label=="JWST" else D(0)
        rows.append((v,d,1/((sd*86400)**2+s*s)))
    k=3 if quadratic else 2
    A=[[sum(w*v[i]*v[j] for v,d,w in rows)for j in range(k)]for i in range(k)]
    b=[sum(w*v[i]*d for v,d,w in rows)for i in range(k)]
    beta=solve(A,b)
    chi=sum(w*(d-sum(a*b for a,b in zip(v,beta)))**2 for v,d,w in rows)
    se=sqrt(float(solve(A,[D(int(j==k-1)) for j in range(k)])[-1]))
    return float(beta[-1]),se,float(chi),float(chi)+k*log(len(rows))

def main():
    if len(sys.argv)!=2:raise SystemExit("usage: python3 replay.py timing.csv")
    p=Path(sys.argv[1])
    assert sha256(p.read_bytes()).hexdigest()==DATA_SHA,"Source checksum mismatch"
    with p.open() as f:rows=list(csv.DictReader(f))
    def trial(v,jitter=0,only=False):
        q=fit(v,True,jitter,only)
        l=fit(v,False,jitter,only)
        return q[0],q[1],q[2],q[3]-l[3]
    nominal=trial(rows)
    assert abs(nominal[0]+23.7656)<.001 and abs(nominal[-1]+2.3139)<.001
    print("sample; Pdot (ms/yr), formal SE, chi2 quadratic, BIC quadratic minus linear")
    print("all 12:", tuple(round(v,4)for v in nominal))
    for j,row in enumerate(rows):
        print("omit",row["T_mid"],tuple(round(v,4)for v in trial(rows[:j]+rows[j+1:])))
    print("omit two sub-1.1-second JWST timings:", tuple(round(v,4)for v in trial([r for r in rows if r["Label"]!="JWST" or float(r["Uncertainty"])*86400>=1.1])))
    for j in (1,2):
        v=trial(rows,j,True)
        print(f"JWST-only {j}-second floor:",tuple(round(a,4)for a in v))
        assert v[-1]>0
    G=6.67430e-11; M=.644*1.98847e30
    m=.101*1.89813e27; a=.0538*149597870700
    E=G*M*m/(2*a)
    sig=5.670374419e-8; r=.8*71492000
    for T in (345,420,460,500):
        L=4*pi*r*r*sig*T**4
        p_dot=-1.5*L/E*float(P)*86400*float(Y)*86400*1000
        print(f"{T} K: {L:.4g} W, {p_dot:.4f} ms/yr assuming steady orbit-powered heating")

if __name__=="__main__":main()
