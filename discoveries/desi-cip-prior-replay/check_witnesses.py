"""Evaluate stored candidates independently of the upstream likelihood/model."""
import argparse
import json
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from pathlib import Path

p=argparse.ArgumentParser()
p.add_argument('--package',type=Path,default=Path(__file__).resolve().parent/'cip')
p.add_argument('--witnesses',type=Path,default=Path(__file__).resolve().parent/'witnesses.jsonl')
args=p.parse_args()
base=args.package/'data'
d=np.load(base/'lrg_multipoles.npz')
s=d['s']
pos=[(s>=40)&(s<=200),(s>=40)&(s<=140)]
def vec(x):
    return np.concatenate((x[...,0,pos[0]],x[...,1,pos[1]]),axis=-1)
measure=np.concatenate([vec(d['xi_'+x]) for x in ('num','lumw1c')])
loo=np.column_stack([vec(d['jk_'+x]) for x in ('num','lumw1c')])
n,m=loo.shape
C=np.cov(loo,rowvar=False,bias=False)*(n-1)**2/n
hart=(n-m-2)/(n-1)
T=np.load(base/'templates'/'templates_fog.npz')
x=T['s']; k=T['kstars']; v=T['sigv']
f=float(T['growth_f'])
interp={a:RegularGridInterpolator((k,v),T[a],bounds_error=False,fill_value=None)
        for a in T.files if a.startswith(('A','B'))}
for line in args.witnesses.read_text().splitlines():
    obj=json.loads(line)
    B=obj['B_CIP']
    (bn,bl,dn,dl,un,ul,wn,wl,amc,kst,sig)=obj['parameters_without_B_CIP']
    pows=np.square([dn,dl])
    if B=='infinity':
        dn=dl=0.
    else:
        sc=obj['scaling']
        dn,dl=dn/sc,dl/sc
        pows*=B/sc**2
    assert 0<=bn<=5 and 0<=bl<=5 and max(abs(dn),abs(dl))<=10
    assert abs(un)<=.0015 and abs(wn)<=.0015 and abs(ul)<=.01 and abs(wl)<=.01
    assert 0<=amc<=6 and 0<=kst<=10 and 0<=sig<=12
    tabs={a:i((kst,sig)) for a,i in interp.items()}
    i=np.clip(np.searchsorted(k,kst)-1,0,len(k)-2)
    w=(kst-k[i])/(k[i+1]-k[i])
    xi1=(1-w)*T['xi1'][i]+w*T['xi1'][i+1]
    pred=[]
    for bt,bd,off0,off2,amp in zip([bn,bl],[dn,dl],[un,ul],[wn,wl],pows):
        for ell,off in ((0,off0),(2,off2)):
            b=bt**2*tabs[f'A{ell}_0']+2*bt*f*tabs[f'A{ell}_1']+f*f*tabs[f'A{ell}_2']
            broad=b+amc*np.gradient(b,x)*xi1 if ell==0 else b
            out=broad+2*bd*(bt*tabs[f'B{ell}_0']+f*tabs[f'B{ell}_1'])+off
            dest=s[pos[ell//2]]
            a=np.interp(dest,x,out)
            if ell==0:
                a+=amp*np.interp(dest,x,T['xi_cip'])
            pred.extend(a)
    error=measure-np.asarray(pred)
    check=hart*(error @ np.linalg.solve(C,error))
    assert abs(check-obj['chi2'])<.002,(check,obj['chi2'])
    print(f'{str(B):>10s}  chi^2={check:.9f}')
