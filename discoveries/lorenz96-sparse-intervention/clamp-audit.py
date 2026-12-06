"""Compare the same held-out natural-input loss with X frozen for both targets."""
import numpy as np
import sparse_audit as s
z=np.load('truth.npz');s.x,s.y=z['x'],z['y']
orig=s.avg
from sparse_audit import sample,design,force,avg
rng=np.random.default_rng(387)
ti=np.repeat(np.arange(12),500);tt=rng.integers(50,2300,len(ti))
xi,yi,pi,ni=sample(s.x,s.y,ti,tt)
i=np.repeat(np.arange(12,16),160);k=np.tile(np.arange(100,2500,15),4)
x,y,p,n=sample(s.x,s.y,i,k)
ii=rng.choice(len(ti),8,replace=False)
a=np.mean((force(xi[ii],yi[ii],.15)-force(xi[ii],yi[ii],-.15))/.30)
for hist in (False,True):
    x0,z0=design(xi,yi,pi,hist); x1,z1=design(x,y,p,hist)
    scale=z0.std(0);scale[scale<1e-12]=1
    c=z0.mean(0);c[0]=0
    z0,z1=(z0-c)/scale,(z1-c)/scale
    T=avg(s.held(xi,yi))-avg(yi)
    test=avg(s.held(x,y))-avg(y)
    reg=np.linalg.lstsq(z0,np.column_stack([x0,T]),rcond=1e-9)[0]
    R=np.column_stack([x0,T])-z0@reg
    theta=R[:,0]@R[:,1]/(R[:,0]@R[:,0])
    V=np.column_stack([x1,test])-z1@reg
    mse=lambda x:np.mean((V[:,1]-x*V[:,0])**2)
    b=np.linalg.lstsq(np.column_stack([z0,x0]),T,rcond=1e-9)[0]
    assert abs(b[-1]-theta)<1e-12
    print('history',hist,'held/held',theta,'anchor',a,'loss ratio',mse(a)/mse(theta))
