from pathlib import Path
import numpy as np
from math import sqrt
tunit=.977792221
base=None
if Path("gaia.res").stat().st_size:
    base=np.loadtxt("gaia.res")[:,0]>=0
print("scenario n direct-mergers any-primary-absorbed first-passage-med-Gyr min-sep-med-kpc negative-log-trajectory-count paired-diff-pp paired-mcse-pp paired-flips")
for f in sorted(Path(".").glob("*.res")):
    if not f.stat().st_size:continue
    r=np.loadtxt(f)
    if len(r)!=10000:continue
    m=r[:,0]>=0
    t=np.median(r[m,0])*tunit if m.any() else float("nan")
    mall=int(m.sum())
    dn=int(r[:,3].sum())
    if base is not None:
        cp=m.astype(float)-base.astype(float)
        diff=100*cp.mean();se=100*cp.std(ddof=1)/sqrt(len(r));flips=np.count_nonzero(cp)
    else:diff=se=float("nan");flips=-1
    print(f.stem,len(r),dn,mall,round(t,4),round(np.median(r[:,2]),3),int(r[:,1].sum()),round(diff,3),round(se,3),flips)
