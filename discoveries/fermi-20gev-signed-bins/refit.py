"""Re-evaluate the published b and W spectral fits with signed bins."""
from pathlib import Path
from functools import lru_cache
import hashlib,json,sys
import numpy as np
PIN='9a854153f6b27dc1c7c64ddbbd745321a47dd44e'
J=8.93e14*(1.98841e30*5.60959e26/(3.0857e21)**3)**2*3.0857e21
MASS=np.linspace(20,2000,200)
P=Path(sys.argv[1] if len(sys.argv)>1 else 'upstream')/'Totani_reanalysis'
BASE=P/'robustness'/'envelope'
TAB=P/'data'/'AtProduction_gammas.dat'
for fn,digest in {
 'data/AtProduction_gammas.dat':'64d9467aa7e643b7a8dab4bf783bea12d3bc18c2aa64e8adba45db9b6824fda6',
 'robustness/envelope/ENVELOPE.json':'bbcc3d1aad1f8bdd0bc193c8fb8323613e23759228ec24d5391dff5fd099a15c',
 'robustness/envelope/DM_FITS.json':'f4495c13aa43633fa3c281ef8dea2e77e9ba59762f6214a48844aa161d412119',
 'robustness/bubble_interior/BINT_report.json':'82eeb26d90bb7b0892199464afd517769b4762d094d7c0d4a921d6fd067e8647',
 'mcmc/configs/base_pixelwise.json':'0324ba89c2f4e60be79ecc8258443588f276c94e1490de96af132ea8065bb284'
}.items(): assert hashlib.sha256((P/fn).read_bytes()).hexdigest()==digest,fn
with TAB.open() as fp: cols=fp.readline().split()
DATA=np.loadtxt(TAB,skiprows=1)
UM=np.unique(DATA[:,cols.index('mDM')])
@lru_cache(None)
def templates(E,chan):
 e=np.array(E)
 curves=[]
 for m in MASS:
  z=np.log10(e/m); j=np.searchsorted(UM,m)
  j=np.clip(j,1,len(UM)-1); lo,hi=UM[j-1:j+1]
  d=[]
  for ref in (lo,hi):
   sub=DATA[DATA[:,cols.index('mDM')]==ref]
   o=np.argsort(sub[:,cols.index('Log[10,x]')])
   d.append(np.interp(z,sub[o,cols.index('Log[10,x]')],sub[o,cols.index(chan)],left=0,right=0))
  t=(np.log10(m)-np.log10(lo))/(np.log10(hi)-np.log10(lo))
  curves.append((d[0]+t*(d[1]-d[0]))*e/(np.log(10))*1000*1e-25*J/(8*np.pi*m*m))
 return np.array(curves)
def fit(T,y,s,mask):
 A=T[:,mask]/s[mask]; b=y[mask]/s[mask]
 den=np.sum(A*A,axis=1); norm=np.maximum(0,np.divide(A@b,den,out=np.zeros_like(den),where=den>0))
 chi2=np.sum((norm[:,None]*A-b)**2,axis=1)
 i=np.argmin(chi2)
 return dict(mass=float(MASS[i]),rate=float(norm[i]*1e-25),chi2=float(chi2[i]),bins=int(mask.sum()),selected_idx=np.where(mask)[0].tolist())
fits={m['id']:m for m in json.load(open(BASE/'DM_FITS.json'))['members']}
data=json.load(open(BASE/'ENVELOPE.json'))
base=data['members'][0]['spectrum_e2dnde']
bint=json.load(open(P/'robustness/bubble_interior/BINT_report.json'))
nominal=json.load(open(P/'mcmc/configs/base_pixelwise.json'))['iso_target_e2']
measured=np.array([[base[k][j] for k in ('p16','p50','p84')] for j in range(13)])
coeff=np.array([bint['fbflat']['per_bin'][f'k{j:02d}']['halo_baseline'] for j in range(13)])
assert np.allclose(coeff,[bint['chzflatE']['per_bin'][f'k{j:02d}']['halo_baseline'] for j in range(13)],rtol=1e-12,atol=1e-15)
scales=measured/coeff
assert np.all(scales>0) and np.allclose(scales,scales[:,1,None],rtol=1e-12,atol=0)
need=np.array(base['E_GeV'])
scale=nominal/scales[:,1]
result={}
for m in data['members']:
 if not m.get('spectrum_e2dnde'):continue
 id_=m['id']; d=m['spectrum_e2dnde']; m0=fits.get(id_,{})
 if not m0.get('fits'):continue
 E,y,l,h=(np.asarray(d[x]) for x in ('E_GeV','p50','p16','p84'))
 idx=np.argmin(np.abs(need[:,None]-E[None,:]),axis=0)
 assert np.allclose(need[idx],E,rtol=1e-6)
 conv=scale[idx]
 y,l,h=(a*conv for a in (y,l,h))
 s=(h-l)/2
 ok=np.isfinite(y)&np.isfinite(s)&(s>0)
 before=ok&(y>0)
 r=dict(comparable=m0['chi2_nu_comparable'],foreground=m['family'],negative_floor=float(np.sum((y[ok&(y<0)]/s[ok&(y<0)])**2)),
        signed_bins=int(ok.sum()),negative_energies=E[ok&(y<0)].tolist())
 for c,c0 in [('b','bb'),('W','WW')]:
  T=templates(tuple(E),c)
  f0=fit(T,y,s,before); f1=fit(T,y,s,ok)
  f2=fit(T,y,s,ok&(E>=5.6))
  pub=m0['fits'][c0]
  r.setdefault('published',{})[c0]=dict(chi2=pub['chi2'],rate=pub['sigmav_cm3s'],mass=pub['m_GeV']);
  assert f1['chi2']+1e-9 >= f0['chi2']+r['negative_floor']
  r[c0]=dict(positive=f0,signed=f1,above_5p6=f2)
 result[id_]=r
print(json.dumps(result,indent=2,allow_nan=False))
