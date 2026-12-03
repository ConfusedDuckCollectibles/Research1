from scipy.optimize import linprog
import numpy as np
from verify import ROWS
N=sum(sum(a[1]) for a in ROWS)
obj=[];box=[]
for name,n,g0,m0,g1,m1,dd in ROWS:
    w=sum(n)/N
    for j in range(2):
        obj.extend([(-1)**(j+1)*w/n[j],(-1)**j*w/n[j]])
        box.extend([(g0[j],g0[j]+n[j]-m0[j]),(g1[j],g1[j]+n[j]-m1[j])])
    # Optimize over all missing allocations directly using joint row/col
    # lower bounds, rather than setting missing assignments in advance.
    d=np.array(m1)-np.array(g1)-np.array(dd)
    low=np.array([(dd[1],d[1],g1[1]),(dd[0],d[0],g1[0])])/np.array([n[1],n[0]])[:,None]
    A=np.array([np.broadcast_to(np.eye(3)[i,:,None],(3,3)).ravel() for i in range(3)]
       +[np.broadcast_to(np.eye(3)[i,None,:],(3,3)).ravel() for i in range(3)])
    cost=[0,0,0,1,0,0,1,0,0]
    b=[(0,1)]*9; b[5]=(0,0)
    x=linprog(cost,A_ub=-A,b_ub=-low.ravel(),A_eq=[np.ones(9)],b_eq=[1],bounds=b,method="highs")
    assert x.success
    print(name,x.fun)
for sign in (1,-1):
    x=linprog(np.array(obj)*sign,bounds=box,method="highs")
    assert x.success
    print("temporal",x.fun*sign)
