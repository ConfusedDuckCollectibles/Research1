from pathlib import Path
import numpy as np
import digitize as a
pvals=[[] for _ in range(365)]
temp=[[] for _ in range(365)]
for fi in sorted(Path('aws').glob('3hr-dc22022*')):
 for r in fi.read_text().splitlines()[2:]:
  v=r.split()
  if not v or v[0]!='2022':continue
  i=int(v[1])-1
  te,pr=map(float,v[5:7])
  if 550<pr<730:pvals[i].append(pr)
  if -100<te<0:temp[i].append(te+273.15)
P=np.array([np.mean(i) if i else np.nan for i in pvals])
T=np.array([np.mean(i) if i else np.nan for i in temp])
print('station daily valid pressure and temp',sum(np.isfinite(P)),sum(np.isfinite(T)))
valid=np.isfinite(P)
print('station range P/T, pressure difference median/RMS', np.nanmin(P),np.nanmax(P),np.nanmin(T),np.nanmax(T),np.nanmedian(a.p-P),np.sqrt(np.nanmean((a.p-P)**2)))
print('station mean local 219 K density range',np.nanmin(a.dens(P,219)),np.nanmax(a.dens(P,219)))
vis=lambda T:1.716e-5*(T/273.15)**1.5*(273.15+110.4)/(T+110.4)
for pressure,temps in [(a.p,a.tmean),(P,a.tmean),(P+2,a.tmean),(P,T)]:
 for name,u in [('Eq7',a.ra(a.dens(pressure,temps),a.dt)),('Figure rescale',a.rline*(a.dens(pressure,temps)/1.36)**2)]:
  check=np.nanargmax(u)
  uu=u*(1/temps)/.0045*1.4e-5/vis(temps)
  print(name,round(np.nanmax(u),6),'day',check+1,'>=5 days',int(sum(u>=5)),'temp variable beta,mu max',round(np.nanmax(uu),6),'missing',int(sum(~np.isfinite(u))))
print('matched daily pressure and temperature, sample at DOY 202',P[201],T[201])
assert np.nanmax(a.rline*(a.dens(P,a.tmean)/1.36)**2)<5
