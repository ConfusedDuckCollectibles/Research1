"""M31 central proper-motion sensitivity; units: kpc, km/s, solar mass."""
from math import sin,cos,sqrt,hypot,atan2,pi,radians
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad

G=4.30091727003628e-6
K=4.74047046353335/1000
H0=.0681
OL=.69  # illustrative, not fitted here
lam=OL*H0**2
SUN=np.array([10.6,247,7.6])
REFLEX=np.array([13.2,-1.7,-19.2])  # Sawala et al. §1.1
# Standard ICRS to Galactic Cartesian rotation.
Q=np.array([[-.0548755604162154,-.8734370902348850,-.4838350155487132],
            [ .4941094278755837,-.4448296299600112, .7469822444972189],
            [-.8676661490190047,-.1980763734312015, .4559837761750669]])
a,b=map(radians,[10.68,41.27])
n,e,d=(Q@np.array(w) for w in
       ([cos(b)*cos(a),cos(b)*sin(a),sin(b)],[-sin(a),cos(a),0],
        [-sin(b)*cos(a),-sin(b)*sin(a),cos(b)]))
dist=785.
x=dist*n-np.array([8.2,0,0])
r=np.linalg.norm(x); u=x/r
assert abs(np.dot(e,d))<1e-13

def v3(p,reflex):
    return -301*n+K*dist*(p[0]*e+p[1]*d)+SUN+reflex

def parts(v):
    vr=v@u
    return vr,np.linalg.norm(v-vr*u)

def kepler_elapsed(gm,r,vr,vt):
    v2=vr*vr+vt*vt
    a=1/(2/r-v2/gm)
    h=r*vt
    cen=(1-r/a)
    sen=r*vr/sqrt(gm*a)
    E=atan2(sen,cen) % (2*pi)
    return (E-sen)*sqrt(a*a*a/gm)*.97779222168

def timing(r,vr,vt):
    mn=r*(vr*vr+vt*vt)/2
    gm=brentq(lambda gm:kepler_elapsed(gm,r,vr,vt)-13.8,mn*(1+1e-8),1e10)
    # Independent radial quadrature in the two-body energy equation.
    a=1/(2/r-(vr*vr+vt*vt)/gm)
    ecc=sqrt(1-(r*vt)**2/(a*gm))
    rp,ra=a*(1-ecc),a*(1+ecc)
    z=np.arcsin(sqrt((r-rp)/(ra-rp)))
    # r=rp+(ra-rp)*sin(t)^2; dr/v_r=2r*sqrt(a/gm) dt
    out=quad(lambda t:2*(rp+(ra-rp)*sin(t)**2)*sqrt(a/gm),0,z)[0]
    full=2*quad(lambda t:2*(rp+(ra-rp)*sin(t)**2)*sqrt(a/gm),0,pi/2)[0]
    assert abs((full-out)*.97779222168-13.8)<1e-9
    return gm/G

def bound_lambda(r,vr,vt):
    h2=(r*vt)**2
    def gm(s):
        return h2/s+lam*s**3
    def diff(s):
        en=(vr*vr+vt*vt)/2-gm(s)/r-lam*r*r/2
        up=-h2/(2*s*s)-1.5*lam*s*s
        return en-up
    left=max(r,(h2/(3*lam))**.25)
    s=brentq(diff,left,15*r)
    g=gm(s)
    # Independent check: for fixed masses just above/below the threshold,
    # directly find the outer effective-potential stationary point.
    for f in [.999,1.001]:
        M=f*g
        root=brentq(lambda y:M/y**2-h2/y**3-lam*y,
                    max(r,(h2/(3*lam))**.25),15*r)
        en=(vr*vr+vt*vt)/2-M/r-lam*r*r/2
        top=-M/root+h2/(2*root*root)-lam*root*root/2
        assert (en<top)==(f>1)
    return g/G,s

data={"Gaia DR4 full":(19,-68),"Gaia DR4 blue":(34,-25),
      "Gaia DR4 red":(34,-56),"Wu et al. DR3":(45.9,-20.5)}
print("Sample / frame     vr     vt   bind Newton, with Lambda, timing (1e12 M_sun)")
for name,p in data.items():
    for tag,ref in [("disc",np.zeros(3)),("halo",REFLEX)]:
        vr,vt=parts(v3(p,ref))
        B=r*(vr*vr+vt*vt)/(2*G)
        L,s=bound_lambda(r,vr,vt)
        T=timing(r,vr,vt)
        print(f"{name:16s} {tag}: {vr:7.2f} {vt:7.2f}   {B/1e12:.3f} {L/1e12:.3f} {T/1e12:.3f}")
v=v3(data["Gaia DR4 full"],REFLEX)
t=K*dist*np.column_stack([e,d])
B0=(v@n)**2
opt=-np.linalg.solve(t.T@t,t.T@v)
p0=np.array(data["Gaia DR4 full"])
print("Minimum-norm change to full-sample proper motion for Newtonian binding:")
for mass in [2.3,3.,4.,5.]:
    rad=sqrt(max(0,2*G*mass*1e12/r-B0))/(K*dist)
    need=max(0,np.linalg.norm(opt)-rad)
    print(f"    mass {mass:g}: {need:.2f} microarcsec/yr")
print(f"On-sky measured full-to-blue offset: {np.linalg.norm(np.array(data['Gaia DR4 blue'])-p0):.2f} microarcsec/yr")

# Split-normal-input sensitivity. We use asymmetric scaled standard normals
# exactly as specified for the proper-motion errors in Sawala §2. Central
# uncertainties for source subsets are statistical only; no color covariance
# estimates are published. No posterior probability of actual binding claimed.
rng=np.random.default_rng(20261207)
N=200000
Ds=785+25*rng.standard_normal(N)
R0=8.2+.05*rng.standard_normal(N)
positions=Ds[:,None]*n-R0[:,None]*[1,0,0]
distances=np.linalg.norm(positions,axis=1)
units=positions/distances[:,None]
shared=(-301+rng.standard_normal(N))[:,None]*n
shared+=SUN+rng.standard_normal((N,3))*[1.2,4,.7]
shared+=REFLEX+rng.standard_normal((N,3))*[2,2,2.2]
normal=rng.standard_normal((N,2))
sys=rng.standard_normal((N,2))
for name,(lo,hi) in {
 "Gaia DR4 full":([7,17],[2,2]),
 "Gaia DR4 blue":([18,41],[7,1]),
 "Gaia DR4 red":([17,10],[8,21]),
}.items():
    pm=np.array(data[name])+normal*np.where(normal<0,lo,hi)
    if name.endswith("full"):
        pm+=sys*np.where(sys<0,[2,4],[1,5])
    vs=shared+K*Ds[:,None]*(pm[:,0,None]*e+pm[:,1,None]*d)
    vv=np.sum(vs**2,axis=1)
    vr=np.sum(vs*units,axis=1)
    ht=distances**2*np.maximum(0,vv-vr**2)
    a=np.maximum(distances,(ht/(3*lam))**.25)
    b=15*distances
    for _ in range(47):
        s=(a+b)*.5
        mu=ht/s+lam*s**3
        f=vv/2-mu/distances-lam*distances**2/2+ht/(2*s**2)+1.5*lam*s*s
        a,b=np.where(f>0,s,a),np.where(f>0,b,s)
    masses=[distances*vv/(2*G),(ht/s+lam*s**3)/G]
    out=np.array([np.quantile(m,[.16,.5,.84]) for m in masses])/1e12
    print(f"{name} halo split-normal approximate 16/50/84% mass thresholds:",np.round(out,3).tolist())
