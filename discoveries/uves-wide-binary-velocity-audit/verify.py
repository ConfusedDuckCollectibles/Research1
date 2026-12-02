"""Reconstruct signed nightly measurements and check archived reduction diagnostics."""
import csv,math
from pathlib import Path
R=list(csv.DictReader(Path('frame-results.csv').open()))
P=list(csv.DictReader(Path('pixel-check.csv').open()))
assert len(R)==32 and len(P)==12
for g,label,targets,sign in [
  ('HD926xx','a',('HD 92652','HD 92677'),1),
  ('HD25927','b',('HD 25927B','HD 25927A'),-1)]:
  for w in ('8','13'):
    rr=sorted((r for r in R if (r['group'],r['order'],r['half_ap'])==(g,'7',w)),
         key=lambda r:int(r['frame']))
    assert len(rr)==4 and all(r['object']==targets[i%2] for i,r in enumerate(rr))
    assert all(float(r['atmos_corr'])>.90 and float(r['star_corr'])>.65 for r in rr)
    v=[float(r['bary']) for r in rr]
    t=[float(r['topoc']) for r in rr]
    assert all(abs(x-y-float(r['berv']))<1e-10 for x,y,r in zip(v,t,rr))
    x,y=sign*(v[0]-v[1]),sign*(v[2]-v[3])
    assert (.22<abs(x)<.35 and .22<abs(y)<.35 and x*sign<0 and y*sign<0)
    assert max(abs(v[0]-v[2]),abs(v[1]-v[3]))<.15
    print(g,w,'night 1 / night 2',f'{x:+.4f}/{y:+.4f}',
          'km/s; cross topocentric',f'{sign*(t[2]-t[1]):+.4f}/{sign*(t[0]-t[3]):+.4f}')
  for i,j in [('0','1'),('2','3')]:
    z=[r for r in P if (r['group'],r['frame0'],r['frame1'])==(label,i,j)]
    assert len(z)==1
    z=z[0]; assert int(z['n_windows'])>=33 and abs(float(z['median_lag_pixels']))<.45
print('Independent detector pixel checks passed; inferred magnitudes do not reproduce either released value.')
