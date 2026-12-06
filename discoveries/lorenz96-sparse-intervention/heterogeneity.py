"""State-dependent paired finite-difference response instead of a fixed mean."""
import numpy as np
from cases import tangent
from sparse_audit import force,avg
d=np.load('truth.npz'); x=d['x']; y=d['y']
def select(ids,tt):return x[ids,tt],y[ids,tt]
ids=np.repeat(np.arange(12,16),160);tz=np.tile(np.arange(100,2500,15),4)
xz,yz=select(ids,tz)
test=(force(xz,yz,2)-force(xz,yz,-2))/4
def features(y):
    K=y.reshape(-1,8,32)
    fine=K[:,:,30]-np.roll(K[:,:,31],1,axis=1)-K[:,:,0]
    Y=K.reshape(-1,8,8,4).mean(-1)
    c1=Y[:,:,7];c2=np.roll(Y[:,:,7],1,axis=1);c3=Y[:,:,0]
    return np.column_stack([np.ones(fine.size)]+[a.reshape(-1) for a in (c1,c2,c3)]),fine.reshape(-1)
C,F=features(yz)
mean=test.mean()
ana=.005+.005**2/2*(-10-100*F/32)
assert np.max(abs((ana-.005)/(.005**2/2)+10+100*F/32))<1e-12
for seed in (387,388,389):
    rng=np.random.default_rng(seed)
    id=rng.integers(0,12,8);tt=rng.integers(50,2300,8)
    xx,yy=select(id,tt)
    ylab=(force(xx,yy,.15)-force(xx,yy,-.15))/.30
    D,_=features(yy)
    a=np.linalg.lstsq(D,ylab,rcond=None)[0]
    for name,pr in [('best constant test mean oracle',np.full(len(test),mean)),('8 pairs constant',ylab.mean()),
                    ('8 pairs coarse edge fit',C@a),('analytic second order exact edge',ana)]:
        er=np.asarray(pr)-test
        print(seed,name,'rmse',f'{np.mean(er*er)**.5:.8g}', 'mean bias',f'{er.mean():+.8g}',flush=True)
    print('coeff',seed,a,flush=True)
# Independent direct discretized Jacobian coefficient, all regions and sampled states.
for region in range(8):
    U=np.zeros((len(yz),256));U[:,region*32:region*32+32]=1
    exact=-100*(np.roll(U,-1,axis=1)*(np.roll(yz,-2,axis=1)-np.roll(yz,1,axis=1))
               +np.roll(yz,-1,axis=1)*(np.roll(U,-2,axis=1)-np.roll(U,1,axis=1)))-10*U
    expect=(ana.reshape(-1,8)[:,region]-.005)/(.005**2/2)
    assert np.max(abs(expect-exact.reshape(-1,8,32)[:,region].mean(-1)))<2e-12
