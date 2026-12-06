"""Release-version and Fourier-ablation checks for the public compressed likelihood."""
import numpy as np, scipy.special as sp,json
from pathlib import Path
from scipy.stats import qmc
import released as R
labels=['smbhb_pl','smbhb_pl_free','smbhb_env','cosmic_strings','phase_transition']
bounds=[
 [(-17,-14)],
 [(-17,-14),(0,7)],
 [(-17,-14),(-9.4,-8),(0,4)],
 [(-17,-14),(-1,-.5)],
 [(-12,-5),(-9,-7),(2,4)]]
U=qmc.Sobol(3,scramble=True,seed=98112).random_base2(17)
mods=R.models_from_priors(R.make_priors())
p={l:np.array([min+(max-min)*z for (min,max),z in zip(b,U.T)]).T for l,b in zip(labels,bounds)}
def run(root,label,drop=()):
 full=R.load_kde(root); f=full['freqs']
 mask=np.ones(len(f),bool)
 mask[list(drop)]=False
 k=dict(full,freqs=f[mask],log_density=full['log_density'][mask])
 def result(fix):
  rows={}
  shift=0.5*np.log10(f[0]/min(k['freqs'])) if fix else 0
  for l in labels:
   v=p[l];L=R.evaluate_loglike(k,mods[l][1](k['freqs'],v)+shift)
   z=sp.logsumexp(L)-np.log(L.size)
   rows[l]=float(z)
  return {l:z-rows[labels[0]] for l,z in rows.items()}
 def summary(res):
  return [round(res[l],5) for l in labels]
 row={'product':label,'dropped':drop,'released':result(False),'fixed':result(True) if 0 in drop else None}
 print(label,drop,summary(row['released']),'width fixed',None if row['fixed'] is None else summary(row['fixed']),flush=True)
 return row

def official(k,rho,linear=False):
 grid=k['grid'];D=k['log_density'];d=grid[1]-grid[0]
 assert np.allclose(np.diff(grid),d,rtol=1.e-10,atol=1.e-13)
 L=np.zeros(len(rho))
 edges=np.r_[grid-.5*d,grid[-1]+.5*d]
 for j,y in enumerate(rho.T):
  idx=np.searchsorted(edges,y)-1
  if linear:L+=np.interp(y,grid,D[j],left=D[j,0],right=-np.inf)
  else:L+=np.where(idx<len(grid),D[j,np.clip(idx,0,len(grid)-1)],-np.inf)
 return L
runs=[]
for root in [Path('ceffyl_data'),Path('v2/ceffyl_data')]:
 for nam in ['30f_fs{hd}_ceffyl','30f_fs{hd+mp+dp+cp}_ceffyl_hd-only']:
  K=R.load_kde(root/nam)
  for drop in [(),(0,),(1,),(0,1)]:
   full=K['freqs'];mask=np.array([i not in drop for i in range(len(full))]);used=full[mask]
   k=dict(K,freqs=used,log_density=K['log_density'][mask]);shift=.5*np.log10(full[0]/min(used))
   Z={}; counts={}
   for l in labels:
    s=mods[l][1](used,p[l])+shift
    counts[l]={'prior_fraction_below_some_bin':float((s<k['grid'][0]).any(axis=1).mean())}
    a=official(k,s); b=official(k,s,True)
    counts[l]['posterior_mass_below_some_bin']=float(np.exp(sp.logsumexp(a[(s<k['grid'][0]).any(axis=1)])-sp.logsumexp(a)))
    Z[l]=[float(sp.logsumexp(x)-np.log(len(x))) for x in (a,b)]
   Q={l:[v-b for v,b in zip(Z[l],Z[labels[0]])] for l in labels}
   runs.append({'version':str(root),'product':nam,'drop':drop,'factors':Q,'off_grid':counts})
   print(root,nam,drop,'nearest', [round(x[0],5) for x in Q.values()],'linear',[round(x[1],5) for x in Q.values()],flush=True)
   Path('clip.json').write_text(json.dumps(runs,indent=2))
