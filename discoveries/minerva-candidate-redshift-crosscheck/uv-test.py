"""Narrow test of a no-break smooth continuum plus emission lines around the UDS candidate."""
from pathlib import Path
import numpy as np
from scipy.optimize import nnls,lsq_linear
import xml.etree.ElementTree as ET, math
from importlib.util import module_from_spec,spec_from_file_location
m=spec_from_file_location('fits','read-table.py'); t=module_from_spec(m);m.loader.exec_module(t)
p=t.memfits('uds-catalog.fits')
r=p[np.argmin((p['ra']-34.508456)**2+(p['dec']+5.199438)**2)]
assert r['id']==1080923
filters=['F090W','F115W','F140M','F162M','F150W','F182M','F200W','F210M','F250M','F277W','F300M','F356W','F360M','F410M','F444W','F460M']
Y=np.array([r['f_'+k.lower()] for k in filters]).astype('float64')
E=np.array([r['e_'+k.lower()] for k in filters]).astype('float64')
curves=[]
for k in filters:
 s=ET.parse(Path('filt')/(k+'.xml'))
 td=np.asarray([[float(c.text) for c in el] for el in s.findall('.//TR')])
 x,T=td[:,0]*1e-4,td[:,1]
 assert len(x)>20 and np.all(np.diff(x)>0) and np.all(T>=0)
 W=np.trapezoid(T/x,x)
 curves.append((x,T,W))
def line(l):
 return np.array([np.interp(l,x,u,left=0,right=0)*l/d for x,u,d in curves])
def cont(s,c,z):
 out=[]
 for x,u,d in curves:
  l=np.log(x/3.3)
  out.append(np.trapezoid(np.exp(s*l+c*l*l)*u/x*(x>=.121567*(1+z)),x)/d)
 return np.asarray(out)
def ramp(s,c,breakpoint,width):
 out=[]
 for x,u,d in curves:
  l=np.log(x/3.3)
  v=np.clip((x-breakpoint)/width+.5,0,1)
  a=np.exp(s*l+c*l*l)*u/x*(x>=.121567*(1+breakpoint/.3646-1))
  out.append([np.trapezoid(a*(1-v),x)/d,np.trapezoid(a*v,x)/d])
 return np.asarray(out)
# The relative coefficients in each group are energy flux ratios. Allow free [OII],
# [NeIII], [OIII], [NII], [SII], and widely varying observed Balmer ratios.
def shape(z,dust):
 v=1+z
 def mix(lines):return sum((w*line(v*l) for l,w in lines),np.zeros(len(filters)))
 Halpha=2.74*(1+dust*.8)
 ha=mix([(.4102,.26/(1+dust*1.4)),(.4340,.47/(1+dust)),(.4861,1),(.6563,Halpha)])
 ox3=mix([(.4959,1/2.98),(.5007,1)])
 ni=mix([(.6548,.25),(.6583,.75)])
 si=mix([(.6716,.5),(.6731,.5)])
 ox2=mix([(.3727,1)])
 ne=mix([(.3869,1)])
 return np.array([ha+i*ox3+Halpha*(j*ni+k*si) for i in (0,12) for j in (0,1) for k in (0,.5)]+[ox2,ox2+ne]).T
D=[(s,c) for s in np.linspace(-6,10,33) for c in [-6,-4,-2,0,2,4,6]]
for sys in [0,.05,.10]:
 e=np.hypot(E,sys*np.maximum(Y,0)); y=Y/e
 smooth=(float('nan'),0,0)
 B=[]
 for z in np.unique(np.r_[np.arange(3.3,7.501,.05),[4.875,5.671264,5.7,6.14,6.6]]):
  V0=[(s,c,cont(s,c,z)) for s,c in D]
  for dust in (0,.5,1.,2.,4.):
   V=shape(z,dust)
   for s,c,v in V0:
    X=np.c_[v,V]/e[:,None]
    try: x,res=nnls(X,y,maxiter=90)
    except RuntimeError:
     f=lsq_linear(X,y,bounds=(0,np.inf),tol=1.e-10);assert f.success;x,res=f.x,np.linalg.norm(f.fun)
    B.append((res**2,z,dust,s,c,x))
 best=min(B,key=lambda v:v[0]); hi=min((v for v in B if v[1]>=5.7),key=lambda v:v[0]); lo=min((v for v in B if v[1]<5.7),key=lambda v:v[0])
 fits=[]
 for bp in np.linspace(2.48,2.92,45):
  for s in np.linspace(-3,6,19):
   for c in [-6,-4,-2,0,2,4,6]:
    for width in [.08,.16,.24,.32]:
     X=ramp(s,c,bp,width)/e[:,None]
     co,res=nnls(X,y)
     fits.append((res**2,bp,s,c,width,co))
 edge=min(fits,key=lambda v:v[0])
 print('fractional systematic',sys,'smooth only',smooth)
 print('smooth + lines best',best); print('low redshift best',lo); print('high redshift best',hi)
 print('smooth + edge best',edge)
 z,d,s,c,x=best[1:]; pr=np.c_[cont(s,c,z),shape(z,d)]@x
 print('smooth + lines predictions',[(k,round(obs,4),round(pred,4),round((obs-pred)/err,3)) for k,obs,pred,err in zip(filters,Y,pr,e)])
