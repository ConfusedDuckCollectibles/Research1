"""Two visit offsets/slopes against fixed harmonic; compare blocked predictions."""
import numpy as np
from scipy.linalg import lstsq
np.set_printoptions(precision=3)

def binned(path,minute,drop=0):
    data=np.genfromtxt(path,delimiter=',',names=True)
    tt=data['hour'];vis=data['visit'].astype(int)
    bb=np.floor((tt- np.array([tt[vis==j].min() for j in (0,1)])[vis])*60/minute).astype(int)
    names=data.dtype.names[2:]
    rows=[]
    for j in (0,1):
        ids=np.where(vis==j)[0]
        norm=np.array([np.median(data[n][ids]) for n in names])
        for k in sorted(set(bb[ids])):
            ix=ids[bb[ids]==k]
            if len(ix)<3 or tt[ix].min()-tt[ids].min()<drop or tt[ids].max()-tt[ix].max()<drop:continue
            rows.append([j,np.mean(tt[ix]),*[np.median(data[n][ix])/m-1 for n,m in zip(names,norm)]])
    return np.array(rows),names

def evaluate(path,minutes=10,drop=0):
    a,names=binned(path,minutes,drop)
    v=a[:,0].astype(int);t=a[:,1];Y=a[:,2:]
    I=np.eye(2)[v];tc=t-np.array([t[v==j].mean() for j in (0,1)])[v]
    def F(P):
        p=2*np.pi*t/P
        return np.column_stack([np.sin(p),np.cos(p)])
    nuis=np.column_stack([I,I*tc[:,None]])
    def design(P,mode):
        S=F(P/2);L=F(P)
        if mode=='short': return np.column_stack([nuis,S])
        if mode=='short-with-overtone': return np.column_stack([nuis,S,F(P/4)])
        if mode=='long':return np.column_stack([nuis,S,L])
        if mode=='time-variable-short':return np.column_stack([nuis,S,S*(t-t.mean())[:,None]])
        if mode=='independent-shorts':return np.column_stack([nuis,S*I[:,[0]],S*I[:,[1]]])
        if mode=='independent-shorts-plus-long':return np.column_stack([nuis,S*I[:,[0]],S*I[:,[1]],L])
        raise ValueError(mode)
    def cv(P,mode):
        X=design(P,mode)
        out=np.zeros(Y.shape[1])
        # Contiguous blocks held out in the two visits every pass.
        groups=[np.array_split(np.where(v==j)[0],6) for j in (0,1)]
        for i in range(6):
            test=np.concatenate([g[i] for g in groups]);train=np.ones(len(t),dtype=bool);train[test]=False
            a=lstsq(X[train],Y[train])[0]
            out+=np.sum((Y[test]-X[test]@a)**2,axis=0)
        return out
    def fit(P,mode):
        X=design(P,mode)
        beta=lstsq(X,Y)[0]
        r=Y-X@beta
        return np.sum(r*r,axis=0),beta
    P=11.57
    sh=cv(P,'short');lo=cv(P,'long');vv=cv(P,'time-variable-short')
    a0,b0=fit(P,'short');a1,b1=fit(P,'long')
    print('File',path,'N',len(t),'median minutes',minutes,'edge hours dropped',drop)
    print('Band, CV reduction % vs stable short, transient short, visit-specific short; short amp and fundamental amp in %; rms short, long')
    v0=cv(P,'independent-shorts');v1=cv(P,'independent-shorts-plus-long')
    for i,n in enumerate(names):
        print(n,*np.round(100*(1-np.array([lo[i]/sh[i],lo[i]/vv[i],v1[i]/v0[i]])),1),
              *np.round(100*np.r_[np.linalg.norm(b1[4:6,i]),np.linalg.norm(b1[6:8,i]),np.sqrt([a0[i]/len(t),a1[i]/len(t)])],3))
    # Estimate periods within each training fold, rather than tune on
    # the held-out data. Each band is a separate fit, not independent evidence.
    groups=[np.array_split(np.where(v==j)[0],6) for j in (0,1)]
    fit_cv={}
    for mode in ('long','short-with-overtone','time-variable-short','independent-shorts',
                 'independent-shorts-plus-long'):
        err=np.zeros(Y.shape[1]);chosen=[]
        limits=(8,18) if mode in ('short-with-overtone','time-variable-short','independent-shorts') else (9,15)
        grid=np.arange(limits[0],limits[1]+.001,.05)
        models=np.array([design(p,mode) for p in grid])
        for i in range(6):
            test=np.concatenate([g[i] for g in groups]);tr=np.ones(len(t),dtype=bool);tr[test]=False
            stack=np.stack([lstsq(x[tr],Y[tr])[0] for x in models])
            sq=np.sum((Y[tr][None,:,:]-models[:,tr,:]@stack)**2,axis=1)
            ix=np.argmin(sq,axis=0)
            chosen.append(grid[ix])
            for b,p in enumerate(ix):
                err[b]+=np.sum((Y[test,b]-models[p,test,:]@stack[p,:,b])**2)
        fit_cv[mode]=err
        print('Train-selected base periods (median over folds)',mode,np.round(np.median(chosen,axis=0),3))
    M=fit_cv
    print('Train-tuned CV reduction %, long vs variable short:',
          np.round(100*(1-M['long']/M['time-variable-short']),1))
    print('Train-tuned CV reduction %, long vs short with overtone:',
          np.round(100*(1-M['long']/M['short-with-overtone']),1))
    print('Train-tuned CV reduction %, add long to separate visit shorts:',
          np.round(100*(1-M['independent-shorts-plus-long']/M['independent-shorts']),1))
for p in ('lc-cal-5.csv','lc-cal-7.csv'):
    for edge in (0,.28):
        evaluate(p,10,edge)
