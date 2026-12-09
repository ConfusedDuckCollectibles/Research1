"""A projection-only bound on spurious spiral winding for WaOph 6."""
import numpy as np
from scipy.optimize import brentq
from math import atan2, asin, atan, sqrt, log, tan, cos, radians, degrees, pi

# Viaux et al. Extended Data Table 1: no uncertainty assigned to the grid's
# effective angles, so use the listed transformations as conditional inputs.
true=(47.37,173.54)
cases={
    'profiled grid':((47.30,173.39),(47.50,173.39)),
    'profiled analytic':((46.90,173.39),(47.50,173.89)),
    'separate rings+spiral':((47.40,173.78),(47.90,172.62)),
    'axisymmetric fits':((46.49,172.08),(47.13,172.71)),
}
Mstar=1.056
ref=40.
dt=7.78
r1,r2=34.,60.
gas=lambda r:360*sqrt(Mstar)*r**-1.5
shear=dt*(gas(r1)-gas(r2))
def rot(deg):
    a=radians(deg);c=np.cos(a);s=np.sin(a)
    return np.array([[c,-s],[s,c]])
def proj(assumed,physical=true):
    i,pa=assumed; ip,pap=physical
    return np.diag([1,1/cos(radians(i))])@rot(pap-pa)@np.diag([1,cos(radians(ip))])
def width_exact(m,pitch):
    a,b=np.linalg.svd(m,compute_uv=False)
    k=1/tan(radians(pitch))
    if abs(a-b)<1e-14:return 0.
    h=-(a-b)/(a+b)
    v=acos_clamp(h/sqrt(1+k*k))
    angles=[(-atan(k)+v)/2,(-atan(k)-v)/2]
    vals=[]
    for t in angles:
        x,y=cos(t),np.sin(t)
        xx,yy=a*x,b*y
        angle=atan2(x*yy-y*xx,x*xx+y*yy)
        vals.append(angle-k*log(np.hypot(xx,yy)))
    w=degrees(abs(vals[1]-vals[0]))
    bound=degrees(2*asin((a-b)/(a+b))+abs(k)*log(a/b))
    assert w<=bound+1e-9
    return w
def acos_clamp(x):
    return np.arccos(np.clip(x,-1.,1.))
def width_sample(m,pitch):
    t=np.linspace(0,2*pi,50001)
    v=np.vstack([np.cos(t),np.sin(t)])
    xy=m@v
    a=np.arctan2(v[0]*xy[1]-v[1]*xy[0],np.sum(v*xy,axis=0))
    d=a-np.log(np.linalg.norm(xy,axis=0))/tan(radians(pitch))
    return degrees(float(np.ptp(d)))
def actual_bound(pairs,pitch,physical=true):
    m1,m2=(proj(p,physical) for p in pairs)
    s=np.linalg.svd(m2,compute_uv=False)
    # Every point whose reconstructed radius is at least r1 has true radius
    # >=r1/s_max. Bound |d phase/d log r| on this whole possible interval.
    rad_min=r1/max(1.,s[0])
    deriv=1.5*dt*gas(rad_min)
    offset=max(abs(log(x)) for x in s)
    wind=2*deriv*offset
    return width_exact(m1,pitch)+width_exact(m2,pitch),wind
def simulated_shear(pairs,pitch,phase,kind,physical=true,beta=4.7):
    # Separate the projection bias from the underlying physical change by
    # calculating the crest recovered at each fixed image radius.
    k=1/tan(radians(pitch))
    def psi(r,e):
        y=k*log(r/ref)+radians(phase)
        if e:y+=radians(beta+(dt*(gas(r)-gas(ref)) if kind else 0.))
        return y
    def phi_at(rad,e):
        m=proj(pairs[e],physical)
        def point(r):
            a=psi(r,e)
            return r*(m@np.array([np.cos(a),np.sin(a)]))
        s=np.linalg.svd(m,compute_uv=False)
        q=brentq(lambda r:np.linalg.norm(point(r))-rad,rad/s[0]-.0001,rad/s[-1]+.0001)
        w=point(q)
        arg=atan2(w[1],w[0])
        return psi(q,e)+np.angle(np.exp(1j*(arg-psi(q,e))))
    e1=phi_at(r1,1)-phi_at(r1,0)
    e2=phi_at(r2,1)-phi_at(r2,0)
    return degrees(e1-e2)-kind*shear
if __name__=='__main__':
    print('gas shear over 7.78 years in degrees',shear)
    for pitch in (10.,11.5,15.,20.):
        for name,ps in cases.items():
            m=[proj(q) for q in ps]
            assert all(abs(width_sample(a,pitch)-width_exact(a,pitch))<1e-5 for a in m)
            rig,rad=actual_bound(ps,pitch)
            vals=[]
            for kind in (0,1):
                arc=np.array([simulated_shear(ps,pitch,x,kind) for x in np.linspace(0,360,721)])
                assert np.max(np.abs(arc)) <= rig+(rad if kind else 0.)+1e-6
                vals.append(np.max(np.abs(arc)))
            print(pitch,name,'rigid cap',round(rig,5),'Keplerian cap',round(rig+rad,5),
                  'example maximal on azimuth grid',*[round(x,5) for x in vals])
