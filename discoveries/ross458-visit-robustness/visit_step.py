"""Design-only injection using real GO 5226 timing, no observed flux."""
import numpy as np
a=np.genfromtxt('lc-cal-5.csv',delimiter=',',names=True)
t=a['hour'];v=a['visit'].astype(int)
print('visits (hours):',[(t[v==k].min(),t[v==k].max()) for k in (0,1)])
def wave(P):
    w=2*np.pi*t/P
    return np.column_stack([np.cos(w),np.sin(w)])
def calc(P):
    S=wave(P/2);F=wave(P)
    indicator=np.eye(2)[v];within=t-np.array([t[v==k].mean() for k in (0,1)])[v]
    constant=np.ones_like(t)
    for name,N in [('one offset, no slope',constant[:,None]),
                   ('one offset, one slope',np.column_stack([constant,t-t.mean()])),
                   ('two offsets + separate slopes',np.column_stack([indicator,indicator*within[:,None]]))]:
        X=np.column_stack([N,S,F])
        A=np.linalg.pinv(X)
        B=np.linalg.qr(X)[0]
        assert np.allclose(np.sum(B*B,axis=0),1)
        d=np.linspace(0,2*np.pi,8192,endpoint=False); 
        raw=1+S@(.0095*np.stack([np.cos(d),np.sin(d)]))
        y=raw.copy()
        for j in (0,1):y[v==j]/=np.median(raw[v==j],axis=0)
        z=A@y
        ratio=np.linalg.norm(z[-2:],axis=0)/.0095
        print(P,name,'median and max apparent fundamental (%)',np.median(ratio)*100,np.max(ratio)*100)
        # Largest response to an additive visit step, before normalization.
        step=np.linalg.norm(A[-2:]@indicator[:,1])
        # Remaining fundamental information in the least/most favorable phase
        Q=np.linalg.qr(np.column_stack([N,S]))[0]
        R=F-Q@(Q.T@F)
        w,U=np.linalg.eigh(F.T@F); iF=(U/np.sqrt(w))@U.T
        info=np.linalg.eigvalsh(iF@R.T@R@iF)
        print('  step leakage gain',step,'retained fundamental information',info)
for p in (11.20,11.57,12.0):calc(p)
