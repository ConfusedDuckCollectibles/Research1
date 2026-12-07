#!/usr/bin/env python3
"""Check fitted mass with quadrature and normalized maxima with Powell."""
import numpy as np
from scipy.integrate import quad
from scipy.stats import norm
from scipy.optimize import minimize
from audit import read,CUT,fit,gauss,evaluate,PARAM
for b in ('r','B'):
    _,x,y,sx,sy=read(b)
    cut=CUT[b]
    p,l=fit(x,y,sx,sy,cut,True,False)
    g,m=fit(x,y,sx,sy,cut,True,seed=p)
    def loss(theta):
        return -sum(evaluate(theta,x,y,sx,sy,cut))
    q=minimize(loss,g,method='Powell',bounds=PARAM*2,options={'xtol':1e-9,'ftol':1e-12})
    assert abs(q.fun+m)<.0001,(b,q.fun,m)
    raw=[]
    for xi,ex,ey in zip(x,sx,sy):
        ml,sl=gauss(p[:3],xi,ex,ey)
        mh,sh=gauss(p[3:],xi,ex,ey)
        # Standard coordinates prevent narrow Gaussian peaks from escaping quadrature.
        v=quad(norm.pdf,-np.inf,(cut-ml)/sl,epsabs=1e-11)[0]+quad(norm.pdf,(cut-mh)/sh,np.inf,epsabs=1e-11)[0]
        raw.append(v)
    assert min(raw)>1.6 and max(raw)<=2
    print(b,'Powell alternative normalized lnL',-q.fun,'raw density mass min/max',min(raw),max(raw))
    _,ll=fit(x,y,sx,sy,cut)
    from audit import ic
    for boundary in cut+np.array([-.50,-.25,0.,.25,.50]):
        start,_=fit(x,y,sx,sy,boundary,True,False)
        _,value=fit(x,y,sx,sy,boundary,True,seed=start)
        print(b,'threshold',boundary,'normalized delta AICc/BIC',
              np.subtract(ic(value,6,len(y)),ic(ll,3,len(y))))
