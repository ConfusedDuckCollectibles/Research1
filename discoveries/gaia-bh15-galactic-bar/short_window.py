"""One-integration check for shorter windows in the default calibrated bar."""
import numpy as np
from replay import agama, coords, K, load_hunter
p,_=load_hunter()
w=-37.5; phase=np.deg2rad(-25.)
pot=agama.Potential(potential=p,rotation=[[0,phase],[1,phase+w]])
x,v=coords(n=385)
t,Y=agama.orbit(potential=pot,ic=np.concatenate((x,v/K)).T,time=-1000*K,
                trajsize=2001,accuracy=2e-11,separateTime=True)
t=np.asarray(t[0]);Y=np.stack(Y)
L=Y[:,:,0]*Y[:,:,4]-Y[:,:,1]*Y[:,:,3]
flips=L*L[:,0,None]<0
for T in [10,25,50,100,200,500,1000]:
    i=np.abs(t/K)<=T+1e-9
    nn=np.any(flips[:,i],axis=1)
    print(T,'Myr, central',bool(nn[0]),'posterior draws',np.count_nonzero(nn[1:]),'/',len(nn)-1)
print('central first sampled reversal at',-t[np.flatnonzero(flips[0])[0]]/K,'Myr')
