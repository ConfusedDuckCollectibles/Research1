import argparse,json,pathlib
import numpy as np
import sxs,qnm
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar
from scipy.fft import fft,ifft,fftfreq
from functools import lru_cache
def horizon(a):return a/(1+np.sqrt(1-a*a))
def light(a):return 2/( (2*(1+np.cos((2/3)*np.arccos(-a))))**1.5+a )
@lru_cache(None)
def modes(a,L,n):
 return np.asarray([qnm.modes_cache(s=-2,l=l,m=s*2,n=k)(a=a)[0] if s==1
           else -np.conj(qnm.modes_cache(s=-2,l=l,m=s*2,n=k)(a=a)[0])
           for l in range(2,L+1) for k in range(n+1) for s in (1,-1)])
def transfer(freq,w):
 z=np.ones(len(freq),complex)
 for u in w: z*=(freq+u)/(freq+u.conjugate())
 return z
def tau(freq,w):
 return np.sum(-2*w.imag/(np.abs(np.asarray(freq)[...,None]+w)**2),axis=-1)
def filt(t,d,w,fac=2):
 y=d.copy(); mask=t<t[0]+50
 y[mask]*=(1-np.cos(np.pi*np.arange(mask.sum())/mask.sum()))/2
 f=2*np.pi*fftfreq(fac*len(y),d=t[1]-t[0])
 Y=fft(y,n=fac*len(y))
 F=transfer(f,w)
 assert np.max(np.abs(np.abs(F)-1))<1e-12
 return f,Y*F,Y
def instant(y,t):return np.real(1j*np.gradient(y,t,edge_order=2)/y)
def weighted(t,y,s):
 k=np.abs(t-s)<=3
 return np.sum(np.real(1j*np.conj(y)*np.gradient(y,t))[k])/np.sum(np.abs(y[k])**2)
def read(P,dt):
 P=pathlib.Path(P)
 desc=json.loads((P.parent/(P.name.split(':')[0]+':metadata.json' if ':' in P.name else 'metadata.json')).read_text())
 x=sxs.load(P.resolve())
 Mf=desc['remnant_mass']; a=desc['remnant_dimensionless_spin'][2]
 assert np.linalg.norm(desc['remnant_dimensionless_spin'][:2])<1e-4
 t=x.t/Mf; y=x.data[:,x.index(2,2)]
 j=np.argmax(np.abs(y)); cs=CubicSpline(t,y)
 peak=minimize_scalar(lambda k:-abs(cs(k)),bounds=(t[j-2],t[j+2]),method='bounded',options={'xatol':1e-11}).x
 t=np.arange(-round(300/dt),int((t[-1]-peak-1)/dt))*dt
 return a,t,cs(peak+t),cs(peak+t,nu=1)
def run(P,dt,fac,nLs):
 a,t,h,N=read(P,dt); hor=horizon(a); lr=light(a)
 for L,n in nLs:
  w=modes(round(a,9),L,n)
  iz=np.argmin(np.abs(t)); focus=t>-70
  for name,z in [('h',h),('news',N)]:
   f,Y,X=filt(t,z,w,fac)
   if name=='news':
    # Compare a native-news filter with the derivative of the filtered strain.
    f0,Y0,_=filt(t,h,w,fac)
    derivative=ifft(1j*f0*Y0)[:len(t)]
    ww=ifft(Y)[:len(t)];keep=(t>=-25)&(t<=25)
    check=(np.linalg.norm((derivative-ww)[keep])/np.linalg.norm(ww[keep]))
   else:check=0
   raw=instant(z,t)[iz]
   refs=[('none',0),('zero',tau(0,w)),('peakband',tau(-raw,w))]
   for method,lag in refs:
    r=ifft(Y*np.exp(-1j*f*lag))[:len(t)]
    # Second independent numerical way to apply the global delay.
    if method=='zero':
     r0=ifft(Y)[:len(t)]
     v=CubicSpline(t,r0)(t[iz]-lag,nu=1)/CubicSpline(t,r0)(t[iz]-lag)
     assert abs(instant(r,t)[iz]-(1j*v).real)<max(.005,dt**2)
    tr=(t>=-200)&(t<=160)
    p=np.argmax(np.where(tr,abs(r),0.))
    q=instant(r,t)
    print(P,dt,fac,L,n,name,method, *(f'{v:.7f}' for v in [a,hor,lr,lag,t[p],q[iz],q[p],q[iz]/lr,q[iz]/hor,abs(r[iz])/abs(r[p]),weighted(t,r,t[p]),check]),flush=True)
def main():
 ap=argparse.ArgumentParser()
 ap.add_argument('paths',nargs='+')
 ap.add_argument('--dt',type=float,default=.1)
 ap.add_argument('--pad',type=int,default=2)
 ap.add_argument('--full',action='store_true')
 a=ap.parse_args()
 print('path dt pad L n type ref spin horizon LR shift t_residual_peak omega_at_strain_peak omega_residual_peak ratio_LR ratio_H amp_at_strain_relative_peak weighted_omega_peak commute_error',flush=True)
 for P in a.paths:run(P,a.dt,a.pad,[(3,0),(4,1),(6,2)] if a.full else [(6,2)])
if __name__=='__main__':main()
