from pathlib import Path
import sys
import numpy as np
from andromeda.integrator import integrate
name=sys.argv[1];n=512
with open(name+".bin","rb") as f:
    total=np.fromfile(f,"<i8",1)[0]
    b=np.fromfile(f,"<f8",n*4*12).reshape(n,4,12)
ic={"names":["MW","M31","LMC","M33"],"positions":b[:,:,0:3],"velocities":b[:,:,3:6],
    "masses":b[:,:,6],"concentrations":b[:,:,8]/b[:,:,7]}
q=integrate(ic,dt=.002,t_end=10.22712,track_samples=0)
times=q["merge_time_MW-M31"]
np.save(name+".python.npy",times)
r=np.loadtxt(name+".res",max_rows=n)[:,0]
assert np.array_equal(r>=0,np.isfinite(times))
print(name,n,"agree",int(np.isfinite(times).sum()),"max merge-time absolute delta",np.max(abs(r[r>=0]-times[r>=0]),initial=0.))
