import fitz
import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import brentq
C=299792.458; H=67.36; om=.3153; gamma=.55
Z=np.linspace(0,2.5,25001)
def ez(z):return np.sqrt(om*(1+z)**3+1-om)
def fz(z):return (om*(1+z)**3/ez(z)**2)**gamma
Zr=cumulative_trapezoid(C/(H*ez(Z)),Z,initial=0)
D=np.exp(-cumulative_trapezoid(fz(Z)/(1+Z),Z,initial=0))
R=CubicSpline(Z,Zr); Gr=CubicSpline(Z,D)
axes=[
 [(0,80.05653,5,63.15962),(0,156.02750,2000,146.98138),(0,227.35269,.2,216.08809),(0,311.66519,.005,300.95312)],
 [(0,85.39189,5,67.60725),(0,170.59956,2000,153.70462),(0,229.95085,.2,219.55426),(0,325.90485,.005,307.21280)]
]
doc=fitz.open('paper.pdf')
def curves(fig,interp=CubicSpline):
    ds=[d for d in doc[fig+4].get_drawings() if d['color'] and np.linalg.norm(np.array(d['color'])-[.07,.30,.76])<.001 and len(d['items'])>100]
    assert len(ds)==4
    ret=[]
    for d,cal in zip(ds,axes[fig]):
        assert all(i[0]=='l' for i in d['items'])
        xy=np.array([tuple(d['items'][0][1])]+[tuple(i[2]) for i in d['items']])
        z=(xy[:,0]-64.03271484375)*2.5/(284.89227294921875-64.03271484375)
        y0,py0,y1,py1=cal
        yy=y0+(xy[:,1]-py0)*(y1-y0)/(py1-py0)
        assert np.all(np.diff(z)>0)
        ret.append(interp(z,yy))
    return ret
def assess(fig,interp=CubicSpline):
 h,v,d,p=curves(fig,interp)
 vz=v(Z); rz=R(Z); s=(ez(Z)*fz(Z)*D/(1+Z))/fz(0)
 # Eq 8. Eq 15 integrated independently using lightcone density rescaled to present.
 hh=-H*fz(Z)*d(Z)/3
 vvia=np.divide(-H*ez(Z)*fz(Z)*D/(1+Z)*cumulative_trapezoid(rz**2*d(Z)/D*C/(H*ez(Z)),Z,initial=0),rz**2, out=np.zeros_like(rz),where=rz>0)
 # Potential via reconstructed velocities, no fit parameters; boundary by observed figure.
 integrand=1.5*om*H/(C**2*fz(0))*vz/s*C/(H*ez(Z))
 pi=cumulative_trapezoid(integrand,Z,initial=0);pvia=(pi[-1]-pi)*D*(1+Z)
 # Eq 36: along sky radial component at fixed time, unlike a derivative along light cone.
 def rad(z):return 3*h(z)-2*v(z)*(1+z)/(R(z)*ez(z))
 def rad2(z):
  # Direct finite-difference evaluation of the velocity at fixed time, not along the light cone.
  eps=0.0001
  g=lambda x:ez(x)*fz(x)*Gr(x)/(1+x)/fz(0)
  return (1+z)*g(z)*(v(z+eps)/g(z+eps)-v(z-eps)/g(z-eps))/(R(z+eps)-R(z-eps))/ez(z)
 def RR(z,hf):return 1-om+ez(z)**2*(hf(z)/H)*(2+hf(z)/H)
 def splinecross(hf):
  zz=np.arange(.02,1.101,.001)
  ss=CubicSpline(zz,RR(zz,hf))
  return [float(t) for t in ss.derivative().roots(extrapolate=False) if .025<t<1.095 and ss(t)>0 and abs(ss.derivative(2)(t))>.7]
 print('fig',fig+1,interp.__name__)
 error=lambda a,b: tuple(np.round([np.max(np.abs(a-b)),np.sqrt(np.mean((a-b)**2))],5))
 print('deltaH eq8 max/rmse',error(h(Z),hh),'v eq15 max/rmse',error(vz,vvia),'phi eq18 max/rmse',error(p(Z),pvia))
 for z in [.05,.075,.1,.125,.15,.175,.2,.25,.295,.35,.4,.51,.706,.93,1.317,1.484,2.33]:
  print(z,'vol/rad/rad-dv/v', *(round(float(x),4) for x in [h(z),rad(z),rad2(z),v(z)]))
 print('crossings',splinecross(h),splinecross(rad))
 print('jerk',' '.join(str(round(1-3.675*v(z)/s[round(z/.0001)]/H/R(z),4)) for z in [.05,.1,.15,.2]))
if __name__=="__main__":
 for i in range(2):
  for m in (CubicSpline,PchipInterpolator):assess(i,m)
