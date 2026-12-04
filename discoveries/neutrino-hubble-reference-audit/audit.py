from pathlib import Path
from numpy.polynomial.legendre import leggauss
import numpy as np
from scipy.integrate import simpson
path=Path(__import__("os").environ.get("ICETRACKS_DIR","inputs")).resolve()
def arr(f):
 return np.array([[float(x) for x in s.replace('"','').split()] for s in f.read_text().splitlines() if s.strip() and not s.startswith('#')])
sources=["NGC 1068","NGC 4151","NGC 7469","NGC 3079","NGC 1194","CGCG 420-015","Cygnus A","LEDA 166445","NGC 4992","Mrk 1498","MCG +4-48-2","Mrk 417"]
y=np.array([67.5,33.4,15.7,24.7,23.6,33.6,8.3,1.9,15.1,30.6,43.6,6.7])
s=np.array([15.9,13.9,12.5,12.5,14.3,15.2,10.6,14.7,15.5,14.9,16.8,11.0])
g=np.array([3.24,2.87,2.40,4.00,3.20,3.16,2.07,4.00,3.15,4.00,3.48,3.83])
z=np.array([.0038,.0033,.0163,.0037,.0136,.0294,.0561,.0370,.0251,.0548,.0140,.0327])
f=np.array([7.72,18.09,2.69,3.33,3.87,1.77,4.93,1.61,2.34,1.86,4.32,1.73])
dec=np.array([-.0,39.4,8.9,55.7,-1.1,4.1,40.7,54.7,11.6,51.8,25.7,23.0])
irs={k:arr(path/'irfs'/f'{k}_effectiveArea.tab') for k in ['IC40','IC59','IC79','IC86']}
T={k:0 for k in irs}
for p in (path/'uptime').glob('*.tab'):
 q=arr(p);k=p.name[:4]; assert np.all(q[:,1]>q[:,0]) and np.all(q[1:,0]>=q[:-1,1]);T[k]+=(q[:,1]-q[:,0]).sum()*86400
def idiff(lo,hi,p):
 return (hi**p-lo**p)/p if abs(p)>1e-14 else np.log(hi/lo)
def response(lo,hi,ndec=dec,ng=g,numerical=False):
 C=[]
 for d,gi in zip(ndec,ng):
  c=0
  for k,ir in irs.items():
   ar=ir[(d>=ir[:,2])&(d<ir[:,3])]
   l=np.maximum(10**ar[:,0],lo); h=np.minimum(10**ar[:,1],hi); valid=h>l
   L=l[valid]; H=h[valid]; A=ar[valid,4]
   if not numerical:
    r=idiff(L,H,1-gi)
   else:
    nodes,wt=leggauss(12)
    L,H=np.log(L),np.log(H)
    r=((H-L)*.5)*(np.exp((1-gi)*((H+L)[:,None]*.5+((H-L)[:,None]*.5)*nodes))@wt)
   c+=T[k]*(A@r)
  C.append(c/idiff(lo,hi,2-gi))
 C=np.array(C)
 return C

def cosm(z):
 t=np.linspace(0,1,1001)
 zz=z[:,None]*t[None,:]
 return 299792.458*(1+z)*z*simpson((.315*(1+zz)**3+.685)**(-0.5),x=t,axis=1)
