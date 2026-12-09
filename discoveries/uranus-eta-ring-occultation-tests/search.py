import numpy as np
from pathlib import Path
import argparse
p=argparse.ArgumentParser()
p.add_argument("--half",type=float,default=.5)
p.add_argument("--step",type=float,default=.0005)
p.add_argument("--trials",type=int,default=999)
p.add_argument("--wide",action="store_true")
p.add_argument("--weight",action="store_true")
p.add_argument("--date-df",action="store_true")
p.add_argument("--independent",action="store_true")
p.add_argument("--within",action="store_true")
p.add_argument("--seed",type=int,default=299762)
p.add_argument("data",nargs="?",default="anc/datafile5.txt")
args=p.parse_args()
def inputrows(path='anc/datafile5.txt'):
 return [(int(x[0]),x[5:25].strip(),x[26:32].strip(),float(x[56:65]),float(x[66:82])/86400,float(x[83:91])) for x in Path(path).read_text().splitlines() if len(x)>100 and x[:2] in [f'{i} ' for i in range(1,7)]]
rows=inputrows(args.data)
dates=np.unique([r[1][-10:] for r in rows])
rng=np.random.default_rng(args.seed)
sign=rng.choice([-1,1],size=(len(rows) if args.independent else len(dates),args.trials))
globalmax=np.zeros(args.trials+1)
targetmax=np.zeros(args.trials+1)
stats=[]
a=(41837.1708,42234.9071,42571.1554,44718.4632,45661.0610,47176.0153)
def center(radius, m):
 z=(25559/radius)**2
 base=5793951.322/radius**3
 J2,J4=.003510561,-.00003426361
 n=np.sqrt(base*(1+1.5*J2*z-15/8*J4*z*z))
 k=np.sqrt(base*(1-1.5*J2*z+45/8*J4*z*z))
 return np.rad2deg(n-k/m)*86400
for ring in range(1,7):
 ind=[i for i,r in enumerate(rows) if r[0]==ring]
 er=[rows[i] for i in ind]
 fs=np.array([r[1][-10:] for r in er])
 ii=np.searchsorted(dates,fs)
 groups=[np.flatnonzero(fs==d) for d in np.unique(fs)]
 wgt=np.ones(len(er))
 if args.weight:
  _,ib,ct=np.unique(fs,return_inverse=True,return_counts=True)
  wgt=1/ct[ib]
 sqrt=np.sqrt(wgt)
 y=np.array([r[-1] for r in er])
 if args.within:
  for g in groups:y[g]-=y[g].mean()
 else:
  y-=np.average(y,weights=wgt)
 signs=sign[ind if args.independent else ii]
 yy=np.column_stack((y,y[:,None]*signs))
 if not args.within:
  yy-=np.average(yy,axis=0,weights=wgt)
 yy*=sqrt[:,None]
 vv=np.sum(yy*yy,axis=0)
 yy=(yy/np.sqrt(vv)).astype('float32')
 t=np.array([r[-2] for r in er]);t-=t.mean()
 l=np.array([r[-3] for r in er])
 rm=np.zeros_like(globalmax)
 for m in list(range(-25,0))+list(range(1,26)):
  if args.wide and (ring,m)!=(6,-17):continue
  w0=center(a[ring-1],m)
  w=w0+np.arange(-round(args.half/args.step),round(args.half/args.step)+1)*args.step
  p=np.deg2rad(abs(m)*(l[None,:]-w[:,None]*t[None,:]))
  c=np.cos(p);s=np.sin(p)
  if args.within:
   for g in groups:
    c[:,g]-=c[:,g].mean(axis=1,keepdims=True)
    s[:,g]-=s[:,g].mean(axis=1,keepdims=True)
  else:
   c-=np.average(c,axis=1,weights=wgt)[:,None]
   s-=np.average(s,axis=1,weights=wgt)[:,None]
  c*=sqrt;s*=sqrt
  c/=np.linalg.norm(c,axis=1)[:,None]
  s-=np.sum(c*s,axis=1)[:,None]*c
  s/=np.linalg.norm(s,axis=1)[:,None]
  cc=np.asarray(c,dtype='float32')@yy
  ss=np.asarray(s,dtype='float32')@yy
  R=cc**2+ss**2
  mx=R.max(axis=0)
  # Standard normalization for equal-weight Gaussian observations only; used
  # as a monotone ranking statistic here and empirically calibrated by flips.
  df=len(er)-(len(groups) if args.within else 1)-2
  if args.date_df: df=len(groups)-3
  f=df*mx/(2*(1-mx))
  j=np.argmax(R[:,0]);stats.append((float(f[0]),ring,m,float(w[j]),float(mx[0])))
  np.maximum(rm,f,out=rm)
  if (ring,m)==(6,-17):
   targetmax=f
 np.maximum(globalmax,rm,out=globalmax)
 print('ring',ring,len(er),'unique dates',len(np.unique(fs)),'max f',round(rm[0],5),flush=True)
rank=sorted(stats,reverse=True)
print("top",rank[:10])
print("target",next(x for x in stats if x[1:3]==(6,-17)))
for name,arr in [('target',targetmax),('family at target',globalmax),('family at maximum',globalmax)]:
 cut = arr[0] if name.endswith('maximum') else targetmax[0]
 exceed=np.count_nonzero(arr[1:]>=cut)
 print(name,f"{exceed}/{args.trials}",'plus-one',(exceed+1)/(args.trials+1))
