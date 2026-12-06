"""Audit selected published central-value graphics; not a likelihood refit."""
import json
import numpy as np
j=json.load(open("vectors.json"))
Bfit=28786.90
print("Plot, data, background, background from data/ratio, stacked extra, B vs printed")
for key,a in j.items():
    if key in ("figaux_02","figaux_05f"):continue
    sl=slice(-6,None) if key=="fig_04" else slice(None)
    n,b,s,r=[np.array(a[q])[sl] for q in ('data','bkg','sig','ratio')]
    valid=(n>0)&(r>0)
    ratio_sum=(n[valid]/r[valid]).sum()+b[~valid].sum()
    print(f"{key:12s} {sum(n):9.2f} {sum(b):9.2f} {ratio_sum:9.2f} {sum(s):8.2f} {sum(b)-Bfit:+8.2f}")
print("Sphericity-D shape comparisons after separately scaling each shape to unit area")
for key in ('fig_02','figaux_06f'):
    a=j[key]
    for name in ('data','bkg','sig'):
        x=np.array(a[name])
        print(key,name, "fraction D>=0.5",x[len(x)//2:].sum()/x.sum(),
              "fraction D>=0.7",x[round(.7*len(x)):].sum()/x.sum())
