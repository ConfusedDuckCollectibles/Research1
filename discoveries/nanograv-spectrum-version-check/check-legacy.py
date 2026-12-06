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
allrows=[]
for root in [Path('ceffyl_data'),Path('v2/ceffyl_data')]:
 for templ in ['30f_fs{hd}_ceffyl','30f_fs{hd+mp+dp+cp}_ceffyl_hd-only']:
  G=root/templ
  if not G.exists():raise FileNotFoundError(G)
  for drop in [(),(0,),(1,),(0,1)]:
   allrows.append(run(G,str(G),drop));Path('replay.json').write_text(json.dumps(allrows,indent=2))
