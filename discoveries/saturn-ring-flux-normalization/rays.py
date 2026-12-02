from flux import GM, RS, mean
import numpy as np
from scipy.stats import qmc
R1,R2=1.24,2.27
bands=((1.24,1.52),(1.52,1.95),(1.95,2.27),(1.76,1.84))
def ray(u,seed,k):
    # Isotropic incoming directions; the irrelevant rotation about z is quotiented out.
    a=GM/(RS*u*u)
    x=qmc.Sobol(3,scramble=True,seed=seed).random_base2(k)
    cz=2*x[:,0]-1
    sz=np.sqrt(1-cz*cz)
    v=np.stack((sz,np.zeros_like(cz),cz),axis=1)
    g=2*np.pi*x[:,1]; c=np.cos(g); s=np.sin(g)
    bh=np.stack((cz*c,s,-sz*c),axis=1)
    b=np.sqrt(x[:,2]*(R2*R2+2*a*R2))
    h=np.cross(bh,v)
    ev=v+b[:,None]*bh/a
    ecc=np.linalg.norm(ev,axis=1)
    eh=ev/ecc[:,None]
    pv=b*b/a
    qp=pv/(1+ecc)
    nh=np.cross(np.broadcast_to([0.,0.,1.],h.shape),h)
    nh/=np.linalg.norm(nh,axis=1)[:,None]
    oh=np.cross(h,eh)
    T=[];R=[]
    for sg in (1,-1):
        cos=sg*np.sum(nh*eh,axis=1);sin=sg*np.sum(nh*oh,axis=1)
        den=1+ecc*cos
        rr=np.divide(pv,den,out=np.ones_like(den)*100,where=den>0)
        T.append(np.where((rr>=R1)&(rr<=R2)&((sin<0)|(qp>=1)),np.arctan2(sin,cos),20.))
        R.append(rr)
    first=np.where(T[0]<T[1],R[0],R[1])
    first[np.minimum(T[0],T[1])>10]=-1.
    answer=[]
    for lo,hi in bands:
        area=(R2*R2+2*a*R2)/(hi*hi-lo*lo)
        answer.append(2*area*np.mean((first>=lo)&(first<hi)))
    return answer
for u in [1.,4.3,6.8,14.4,300.]:
    F0=np.array([mean(r1,r2,u) for r1,r2 in bands])
    a=np.array([ray(u,s,18) for s in [24,83,102,111]])
    mf=a.mean(axis=0)
    rel=abs(mf/F0-1)
    print('u',u,'analytic',np.round(F0,5),'rays',np.round(mf,5),'relative err',np.round(rel,5))
    assert max(rel)<.015
