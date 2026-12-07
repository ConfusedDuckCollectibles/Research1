"""Check prior sensitivity using only released posterior chains."""
from pathlib import Path
import argparse
import numpy as np
import math
p=argparse.ArgumentParser()
p.add_argument('--package',type=Path,default=Path(__file__).resolve().parent/'cip')
args=p.parse_args()
source=args.package/'data'/'chains'
conversion=1/math.sqrt(2*math.pi**2*2.1e-9)
def read(tag):
    x=np.load(source/f'chain_mp_lumw1c_{tag}_q140_fog.npz')
    names=list(x['names'])
    W=x['weights']
    vals=x['derived'] if 'derived' in x else x['samples']
    q=x['active'].tolist() if 'derived' not in x else list(range(len(names)))
    a,l,b=[vals[:,q.index(names.index(k))] for k in ('BnD','BLD','Bcip')]
    return a,l,b,W
def quant(x,w,p):
    j=np.argsort(x)
    y=np.cumsum(w[j])
    return float(np.interp(p*y[-1],y,x[j]))
def stats(tag,weight,cap=0.3):
    a,l,b,w=read(tag)
    with np.errstate(divide='ignore',invalid='ignore'):
        w=w*(b<=cap)*weight(a,l,b)
    ok=w>0
    w=w[ok]; a=a[ok]; l=l[ok]; b=b[ok]
    assert len(w)
    print(f'{tag:7s} cap={cap:.4g} '+ 
          f'ESS={w.sum()**2/(w@w):7.1f} '+
          f'95% B_CIP={quant(b,w,.95):.7f} |A|={conversion*np.sqrt(quant(b,w,.95)):.2f} '+
          f'X={quant(b*l*l,w,.95):.7f} V={quant(b*(a*a+l*l),w,.95):.7f}')
print('Released flat-B_CIP chain, varying upper support:')
for cap in (.01,.03,.1,.3):
    stats('cippos',lambda a,l,b:1,cap)
print('Same chain, flat physical amplitude A (density proportional to 1/sqrt(B_CIP)):')
for cap in (.01,.03,.1,.3):
    stats('cippos',lambda a,l,b:1/np.sqrt(b),cap)
print('Re-express cipos chain as product prior; compare direct product chain:')
stats('cippos',lambda a,l,b:(a*a+l*l)*(b*(a*a+l*l)<=.05))
stats('prod',lambda a,l,b:1)
