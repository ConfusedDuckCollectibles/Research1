import json
import h5py,numpy as np
from scipy.linalg import cho_factor,cho_solve
from scipy.spatial.distance import cdist
import sys
from pathlib import Path
import check as c
train=Path('dtau-48-48')
with h5py.File(train/'mf_emulator_flux_vectors_tau1000000.hdf5') as f:
    pp=f['params'][...]; kk=f['kfmpc'][...]; zz=f['zout'][...]; ff=f['flux_vectors'][...].reshape(len(pp),len(zz),len(kk))
lcd=np.array([.015,1.083,.977,1.462e-9,4.099,2.610,2.999,.701,.1457,7.93,.0505,.163,.0015,.00958])
dde=np.array([.082,1.117,.973,1.307e-9,4.076,2.604,2.953,.689,.1401,7.76,.0521,.269,-.065,.00910])
models={}
for i,z in enumerate(zz):
    z=round(float(z),1)
    if not 2.6<=z<=4: continue
    m=json.load(open(train/f'trained_mf/zbin{z:.1f}.json'))
    x=np.array(m['X']); y=np.array(m['Y'])
    ix0=np.argmin(np.linalg.norm(y,axis=1))
    # Normalize using the row where GPy training output is exactly zero.
    med=ff[ix0,i]
    expected=ff[:,i]/med-1
    if not np.allclose(expected,y,atol=1e-6,rtol=1e-6):
        print(z,'Training arrays do not match',np.max(abs(expected-y)),ix0,np.max(abs(y[ix0])))
    assert np.allclose(expected,y,atol=1e-6,rtol=1e-6)
    scale=(np.max(pp,axis=0)-np.min(pp,axis=0))/(np.max(x,axis=0)-np.min(x,axis=0))
    offset=np.median(pp-x*scale,axis=0)
    assert np.allclose((pp-offset)/scale,x,rtol=3e-9,atol=3e-9)
    var=np.asarray(m['kernel']['parts']['0']['variances']); beta=m['kernel']['parts']['1']
    length=np.asarray(beta['lengthscale']); v=beta['variance'][0]
    ker=(x*var)@x.T+v*np.exp(-.5*cdist(x/length,x/length,'sqeuclidean'))
    ker.flat[::len(x)+1]+=m['likelihood']['variance'][0]+1e-8
    alpha=cho_solve(cho_factor(ker),y)
    models[z]=x,var,length,v,alpha,med,scale,offset

def corrections(k,z,q):
    a=np.array([2.2001,1.5083,1.1415,.8633])*((1+z)/3)**np.array([.0134,.0994,.0937,.2943])
    b=np.array([36.449,81.388,162.95,429.58])*((1+z)/3)**np.array([-.0674,-.2287,.0126,-.4964])
    w=(a*np.exp(k[:,None]*b)-1)**-2
    p=(1+z)/3
    dla=1+p**-3.55*(w[:,0:2].sum(axis=1)*q[-3]+w[:,2:4].sum(axis=1)*q[-2])
    t=2271.
    edges=np.r_[0.,np.sqrt(k[1:]*k[:-1]),np.sqrt(k[-1]*k[-2])+2*np.pi/t]
    sf=np.diff(np.sin(t*edges))/np.diff(edges)/t
    sf[0]=np.cos(t*k[0])
    f=q[-1]/-np.expm1(-.0046*(1+z)**3.3)
    return dla*(1+f*f+2*f*sf)
def pred(q,z,k):
    x,var,length,v,alpha,med,scale,offset=models[z]
    p=q[1:11].copy();p[0]*=((1+z)/4)**q[0]
    p=(p-offset)/scale
    m=(1+((x*var)@p+v*np.exp(-.5*np.sum(((x-p)/length)**2,axis=1)))@alpha)*med
    om=q[8]/q[7]**2
    vel=100*np.sqrt(om*(1+z)**3+1-om)/(1+z)
    ks=kk/vel
    assert min(k)>=min(ks) and max(k)<=max(ks)
    a=c.ratio(ks,z)
    norm=corrections(k,z,q)
    return (np.interp(k,ks,m)*norm,np.interp(k,ks,m*a)*norm,np.interp(k,ks,m*a*(ks>=c.kmin))*norm)

if __name__ == "__main__":
    for q in (lcd,dde):
        totals=np.zeros((3,3))
        for z in models:
            ii=np.flatnonzero(c.d[:,0]==z);k=c.d[ii,1];lo=k<.003;hi=~lo
            m,s,t=pred(q,z,k)
            C=c.c[ii]*np.outer(c.err[ii],c.err[ii]); boost=np.outer(np.where(lo,1000.**.5,1),np.where(lo,1000.**.5,1))
            r=m-c.d[ii,2]
            vals=np.array([[c.quad(C*boost,r+e*s),c.quad(C*boost,r+e*t),c.quad(C[np.ix_(hi,hi)],(r+e*t)[hi])] for e in [0,.5,1]])
            totals+=vals
            print('z',z,'limits',np.round(vals.T,3).tolist(), 'ratios', np.round((s/m)[:5]*100,4))
        print('Totals',totals)
