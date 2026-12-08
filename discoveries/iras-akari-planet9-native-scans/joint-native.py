from contextlib import contextmanager
import importlib
import numpy as np
a=importlib.import_module('direct-sweep');b=importlib.import_module('direct-band4')
print('band origins',a.S[0][1],b.S[0][1],flush=True)
for mode,edge,fac in [('soft',.2,1),('soft',.5,1),('gauss',1,1),('free',1,1)]:
 def v(x,hold=None):
    h0,h1=(None,None) if hold is None else tuple(np.array([not ((k<2 and z[1]<3) or (k==1 and 3<=z[1]<30) or (k==2 and z[1]>=30)) for z in c.S]) for c,k in zip((a,b),(hold,hold)))
    return a.values(x,edge,mode,widthfac=fac,hold=h0)+b.values(x,edge,mode,widthfac=fac,hold=h1)
 s=a.run(v,a.S0);m=a.run(v,a.M0)
 print(mode,edge,fac,s,m,s[0]-m[0],flush=True)
 for k,z in [('static',s[1]),('move',m[1])]:
    if mode!='free':
        print(k, 'band parameters',[(float(s[0].sum()),float(s[1][0])) for s in [a.values([z],edge,mode,full=True),b.values([z],edge,mode,full=True)]],flush=True)
