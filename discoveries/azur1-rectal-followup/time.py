from PIL import Image
import numpy as np
a=np.asarray(Image.open('sw2.png').convert('RGB'))
colors=[(235,193,200),(181,221,215),(207,235,248)]
p=np.flatnonzero(np.any([np.all(a[:,140]==c,axis=1) for c in colors],axis=0))
r=np.split(p,np.flatnonzero(np.diff(p)>1)+1)
assert len(r)==110
gr=np.flatnonzero(np.all(a[60]==(234,239,240),axis=1))
ticks=np.array([g.mean() for g in np.split(gr,np.flatnonzero(np.diff(gr)>1)+1)])
assert len(ticks)==19
for mon in [12,18,20,22,24,26,28,30,32,34]:
 x=ticks[mon//2]
 confirmed=observed=unconfirmed=0
 for y0 in r:
  y=int(np.median(y0))
  dark=np.flatnonzero(np.all(a[y]==(203,101,118),axis=1)); dark=dark[(dark>125)&(dark<940)]
  gray=np.flatnonzero(np.all(a[y]==(227,227,222),axis=1)); gray=gray[(gray>125)&(gray<940)]
  to=max(dark,default=0)
  tf=max(to,max(gray,default=0))
  if to>=x-3 and to<=x+3: unconfirmed+=1
  if to>x+3:confirmed+=1
  if tf>x+3:observed+=1
 print(mon,x,confirmed,observed,unconfirmed)
dt=(ticks[-1]-ticks[0])/36
runs=[]
for z in r:
 y=int(np.median(z)); dark=np.flatnonzero(np.all(a[y]==(203,101,118),axis=1)); dark=dark[(dark>125)&(dark<940)]
 yy=np.split(dark,np.flatnonzero(np.diff(dark)>3)+1)
 c=max(yy,key=len)
 runs.append((c[0],c[-1]) if len(c)>0 else (0,0))
for m in [346*12/365.25,12,18,24,30]:
 k=[(en-st+1)/dt for st,en in runs if en>st]
 print('continuous duration months',m,'certain',sum(t>m+.15 for t in k),'borderline',sum(abs(t-m)<=.15 for t in k),'nominal',sum(t>=m for t in k))
for m in [18,24,30,34]:
 x=ticks[m//2]
 print('contains date',m,sum(st<=x and en>x+3 for st,en in runs))
