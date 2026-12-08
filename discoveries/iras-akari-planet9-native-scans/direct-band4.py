"""Independent direct sample fit, no interpolated template-profile tables."""
from band4_shim import S,G,T
from pathlib import Path
import numpy as np,re,json
from scipy.optimize import minimize
from scipy.special import expit
from itertools import product
D=json.load(open('geometry4.json'))
nm=[s[0] for s in S]
wd=np.array([2.7 if int(n.split('_')[3])==55 else 5.05 for n in nm])
B=[D[n] for n in nm]
F=np.array([z[1] for z in B]);C=np.array([z[2] for z in B]);L=np.array([z[5] for z in B]);K=np.array([z[3] for z in B]);scl=np.array([np.linalg.norm(z[0][1]) for z in B])
u=3437.746770784939
xs=[];vs=[];qs=[]
for n in nm:
 path=Path('band4',n.replace('_srcfit','_offset'))
 a=np.loadtxt([r for r in path.read_text().splitlines() if r.strip() and r.strip()[0] in '-0123456789'])
 z=abs(a[:,0])<35
 x=a[z,0]; y=a[z,1]*1e14
 cal=np.array([[float(t) for t in l.split()[:3]] for l in Path("band4",n).read_text().splitlines() if l.strip() and l.strip()[0] in "0123456789-"])
 y*=np.linalg.lstsq(np.column_stack((y,np.ones(len(y)))),np.interp(x,cal[:,0],cal[:,2]),rcond=None)[0][0]
 A=np.column_stack([np.ones(len(x)),x,(x/35)**2])
 q=np.linalg.qr(A)[0]
 raw=Path('band4',n).read_text()
 floor=float(re.search(r'^\\sigma\s*=\s*([^\n]+)',raw,re.M)[1])
 xmask=abs(x)>10
 off=y[xmask]-A[xmask]@np.linalg.lstsq(A[xmask],y[xmask],rcond=None)[0]
 sig=max(.8*np.std(off),floor)
 xs.append(x);vs.append((y-q@(q.T@y))/sig);qs.append((q,sig))
base_p=np.linspace(-3.2,3.2,23)
S0=np.asarray(list(product(base_p,base_p)))
M0=np.asarray(list(product(base_p,base_p,np.linspace(-3.3,3.3,5),np.linspace(-3.3,3.3,5),np.linspace(500,700,7))))
def values(W,edge,func,fwhm=3.03,widthfac=1,hold=None,full=False):
 W=np.asarray(W);p=np.broadcast_to(W[:,None,:2],(len(W),len(S),2)).copy()
 if W.shape[1]>2:
    p-= (u/W[:,4])[:,None,None]*G
    p+=W[:,None,2:4]*T[None,:,None]
 z=(np.sum(p*F,axis=2)-L)/scl
 eta=np.sum(p*C,axis=2)-K
 Y=(expit((wd*widthfac/2-np.abs(eta))/edge) if func=='soft' else np.exp(-4*np.log(2)*(eta/(wd*widthfac))**2))
 if func=='free':Y=np.ones_like(Y)
 v=np.empty((len(W),len(S)));j=np.empty_like(v)
 for i,(x,r,(q,sig)) in enumerate(zip(xs,vs,qs)):
    d=(x[None,:]-z[:,i,None])/fwhm
    A=np.exp(-4*np.log(2)*d*d)/sig
    A-=(A@q)@q.T
    v[:,i]=A@r;j[:,i]=(A*A).sum(axis=1)
 train=np.ones(len(S),dtype=bool) if hold is None else hold
 if func=='free':
    w=np.maximum(v,0)**2/j
    return w[:,train].sum(axis=1)
 v=v*Y;j=j*Y*Y
 e=np.maximum(v[:,train].sum(axis=1),0)/np.maximum(j[:,train].sum(axis=1),1.e-20)
 # Extremely generous cap compared to the claimed 0.24 Jy.
 e=np.minimum(e,2.0)
 score=2*e[:,None]*v-e[:,None]**2*j
 if full:return score,e
 return score[:,train].sum(axis=1)
def run(f,x):
 out=[]
 for i in range(0,len(x),500):out.extend(f(x[i:i+500]))
 oo=np.asarray(out)
 ids=np.argsort(oo)[-30:][::-1]
 if x.shape[1]>2:d=[(-3.2,3.2)]*2+[(-3.3,3.3)]*2+[(500,700)]
 else:d=[(-3.2,3.2)]*2
 opt=[minimize(lambda z:-f([z])[0],x[i],method='Powell',bounds=d,options={"ftol":1.e-7}) for i in ids]
 best=min(opt,key=lambda z:z.fun)
 if -best.fun<oo[ids[0]]:return oo[ids[0]],x[ids[0]]
 return -best.fun,best.x
if __name__ == "__main__":
 for typ,soft,fac in [('soft',.2,1),('soft',.5,1),('soft',.3,1.25),('gauss',1,1),('free',1,1)]:
  f=lambda x:values(x,soft,typ,widthfac=fac)
  s=run(f,S0); m=run(f,M0)
  print(typ,soft,fac,s,m,'gap',s[0]-m[0],flush=True)
