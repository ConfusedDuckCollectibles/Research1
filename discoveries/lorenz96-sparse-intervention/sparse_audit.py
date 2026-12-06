"""Paired one-step forcing labels compared with passive training in one surrogate."""
import numpy as np
from cases import held,tangent
from itertools import combinations_with_replacement
from pathlib import Path

def sample(x,y,ids,times):
    return x[ids,times],y[ids,times],y[ids,times-1],y[ids,times+1]

def design(x,u,v,hist):
    m=lambda z:z.reshape((-1,8,8,4)).mean(-1)
    cur=m(u); prev=m(v)
    z=np.concatenate([cur,np.roll(cur,1,axis=1),np.roll(cur,-1,axis=1)],axis=-1)
    a=[z]
    if hist:a+=[(cur-prev)*20]
    a+=[np.roll(x,1,axis=1)[:,:,None]*.1,np.roll(x,-1,axis=1)[:,:,None]*.1]
    h=np.concatenate(a,axis=-1)
    k=h.reshape(-1,h.shape[-1])
    small=np.concatenate([q.mean(-1,keepdims=True) for q in (cur,np.roll(cur,1,axis=1),np.roll(cur,-1,axis=1))]+[z],-1)
    w=small.reshape(-1,small.shape[-1])
    zt=np.column_stack([w[:,i]*w[:,j] for i,j in combinations_with_replacement(range(w.shape[1]),2)])
    return x.reshape(-1),np.column_stack([np.ones(len(k)),k,zt])

def avg(y):return y.reshape(-1,8,32).mean(-1).reshape(-1)
def force(z,y,eps,nmult=1):
    zz=np.broadcast_to(z,(8,len(z),8)).copy()
    for i in range(8):zz[i,:,i]+=eps
    yy=np.broadcast_to(y,(8,*y.shape))
    h=held(zz,yy,.001/nmult,5*nmult).reshape(8,len(z),8,32).mean(-1)
    return np.stack([h[k,:,k] for k in range(8)],axis=-1).reshape(-1)

def test(seed,n_anchor):
    ids=np.repeat(np.arange(12),500)
    rng=np.random.default_rng(seed)
    tt=rng.integers(50,2300,len(ids))
    train=sample(x,y,ids,tt)
    ids=np.repeat(np.arange(12,16),160)
    tz=np.tile(np.arange(100,2500,15),4)
    test=sample(x,y,ids,tz)
    eps=.15
    xp,yt,yp,yn=test
    targets=avg(yn)-avg(yt)
    dtest=(force(xp,yt,eps)-force(xp,yt,-eps))/(2*eps)
    dhalf=(force(xp,yt,eps/2,2)-force(xp,yt,-eps/2,2))/eps
    A=force(xp,yt,2)-force(xp,yt,-2)
    ix=rng.choice(len(tt),n_anchor,replace=False)
    z,Y,P,N=[v[ix] for v in train]
    anch=(force(z,Y,eps)-force(z,Y,-eps))/(2*eps)
    for hist in (False,True):
        x0,z0=design(*train[:3],hist); x1,z1=design(*test[:3],hist)
        yy0=avg(train[3])-avg(train[1])
        mean=z0.mean(0);std=z0.std(0)
        std[std<1e-12]=1;mean[0]=0
        z0,z1=[(z-mean)/std for z in (z0,z1)]
        # Orthogonalize focal forcing against the same passive covariates.
        reg=np.linalg.lstsq(z0,np.column_stack([x0,yy0]),rcond=1e-9)[0]
        err=np.column_stack([x0,yy0])-z0@reg
        ss=err[:,0]@err[:,1]/(err[:,0]@err[:,0])
        print(seed,hist,'truth',f'{dtest.mean():.8f}','numerics max',f'{abs(dtest-dhalf).max():.3e}',
              'passive',f'{ss:.8f}','paired',f'{anch.mean():.8f}',flush=True)
        expr=np.column_stack([x1,targets])-z1@reg
        for name,b in [('passive',ss),('paired',anch.mean()),('constant',.00485)]:
            e=expr[:,1]-b*expr[:,0]
            inter=(A-4*b)
            print(seed,hist,name,'natural',f'{np.mean(e*e):.9g}','intervention rmse',f'{np.mean(inter*inter)**.5:.9g}',flush=True)

if __name__=='__main__':
    z=np.load('truth.npz');x,y=z['x'],z['y']
    for seed in (387,388,389):test(seed,8)
