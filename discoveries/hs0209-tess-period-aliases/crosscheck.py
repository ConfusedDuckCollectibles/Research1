import ctypes as c, os
import numpy as np
from scipy.optimize import minimize_scalar, brentq
from scipy.stats import chi2
from pathlib import Path
lib=c.CDLL('libcfitsio.so.10')
def read(i):
 p=c.c_void_p(); status=c.c_int(0); hdu=c.c_int()
 lib.ffopen(c.byref(p),os.fsencode(f's{i}.fits'),0,c.byref(status))
 lib.ffmahd(p,2,c.byref(hdu),c.byref(status))
 n=c.c_longlong()
 lib.ffgnrwll(p,c.byref(n),c.byref(status))
 cols=[]
 for name in (b'TIME',b'PDCSAP_FLUX',b'PDCSAP_FLUX_ERR',b'QUALITY'):
  k=c.c_int(); anynull=c.c_int()
  lib.ffgcno(p,0,c.c_char_p(name),c.byref(k),c.byref(status))
  out=np.empty(n.value,dtype=np.float64)
  lib.ffgcvd(p,k,c.c_longlong(1),c.c_longlong(1),n,c.c_double(np.nan),out.ctypes.data_as(c.POINTER(c.c_double)),c.byref(anynull),c.byref(status))
  cols.append(out)
 lib.ffclos(p,c.byref(status))
 assert status.value==0
 t,f,e,q=cols;m=(q==0)&np.isfinite(t+f+e)&(e>0);t,f,e=t[m],f[m],e[m]
 md=np.median(f);m=np.abs(f-md)<5*np.std(f)
 return (t[m]-2450,f[m]/md-1,e[m]/md)
d=[read(x) for x in (42,43,70,71)]
def group(t,y,e,P,model='centers'):
 v=2*np.pi*t/P;c=np.cos(v);s=np.sin(v);w=1/e**2
 T=np.c_[s,c]
 T-=w@T/w.sum();y=y-w@y/w.sum()
 gram=T.T@(w[:,None]*T);cross=T.T@(w*y)
 return gram,cross
def fit(P,inds=(0,1,2,3),free=False):
 g=[group(*d[i],P) for i in inds]
 if free:return sum(v@np.linalg.solve(M,v) for M,v in g)
 M=sum(M for M,v in g); v=sum(v for M,v in g);c=np.linalg.solve(M,v)
 return v@c
for f in (fit,lambda p:fit(p,free=True)):
 mid=minimize_scalar(lambda p:-f(p),bounds=(4.397,4.407) if f is not fit else (4.397,4.401),method='bounded',options={'xatol':1e-11})
 print('fit near published period',mid.x,-mid.fun)
for seed in (4.3493,4.374,4.3991,4.4245,4.4503):
 p=minimize_scalar(lambda p:-fit(p),bounds=(seed-.002,seed+.002),method='bounded',options={'xatol':1e-11})
 delta=fit(4.399118)-fit(p.x)
 unc=''
 if delta<1:
  g=lambda t:fit(4.399118)-fit(t)-1
  unc=(brentq(g,p.x-.008,p.x),brentq(g,p.x,p.x+.008))
 print('alias',p.x,delta,unc)
# Quote only as a conditional model diagnostic, not new significance for planet detection.
print('fixed period chi2 gain from freeing sector phases/amplitudes',fit(4.399118,free=True)-fit(4.399118))
# Reproduce the same period spectrum with a single common offset after sector normalization.
def flatcenter(P):
 t,y,e=[np.concatenate(a) for a in zip(*d)]
 g,h=group(t,y,e,P)
 return h@np.linalg.solve(g,h)
for seed in (4.374,4.3991,4.4245):
 p=minimize_scalar(lambda p:-flatcenter(p),bounds=(seed-.002,seed+.002),method='bounded',options={'xatol':1e-11})
 print('global offset alias',p.x,flatcenter(4.399118)-flatcenter(p.x))
