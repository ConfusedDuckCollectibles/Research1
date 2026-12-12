"""Digitize published KM estimates, not participant data. Pass the already-extracted SVG/PNG."""
import xml.etree.ElementTree as XT
import re
import numpy as np
from PIL import Image
from scipy.ndimage import median_filter
D={}
P={}
for p in XT.parse('km.svg').getroot().iter():
 if not p.tag.endswith('path') or p.get('stroke-width')!='1':continue
 d=p.get('d','');tx=p.get('transform','');rgb=p.get('stroke','')
 if len(d)<1100 or not rgb.startswith('rgb('):continue
 if rgb.startswith('rgb(10.224915%'): arm='sac'
 elif rgb.startswith('rgb(56.864929%'):arm='ctrl'
 else:continue
 q=np.asarray(re.findall(r'[ML]\s*([-0-9.]+)\s+([-0-9.]+)',d),float)
 panel='pfs' if '136.9219' in tx else 'os' if '346.9902' in tx else None
 if panel is None:continue
 t=q[:,0]/((382.0474-88.6189)/25)
 y=1+q[:,1]/(121.4262 if panel=='pfs' else 121.4777)
 assert np.min(np.diff(t))>-1e-4 and np.max(np.diff(y))<1e-4
 D[panel,arm]=t,y
assert len(D)==4
def vst(t,y,z):
 return y[np.searchsorted(t,z,side='right')-1]
def area(t,y,T):
 assert T<t[-1]
 xx=np.r_[0,t[(t>0)&(t<T)],T]
 return np.dot(np.diff(xx),vst(t,y,xx[:-1]))
for (p,a),(t,y) in D.items():
 print(p,a,'landmarks',*(round(vst(t,y,i)*100,2)for i in [6,9,12,15,18]),'rmst',*(round(area(t,y,i),4)for i in [6,9,12,15,18]))
im=np.asarray(Image.open('pcurv-000.png').convert('RGB'),np.int16)
# Locate the baseline by the nearly black segment and then use the x tick grid below it.
black=im.max(2)<85
y0=1970+np.argmax(black[1970:2035,800:5600].sum(1))
xt=(black[y0+8:y0+40,:].sum(0)>=22)
xr=np.flatnonzero(xt)
spl=np.split(xr,np.where(np.diff(xr)>1)[0]+1)
ticks=np.array([np.median(s)for s in spl if len(s)>1 and 835<s[0]<5450])
assert len(ticks)==26,(y0,ticks)
step,x0=np.polyfit(np.arange(26),ticks,1)
assert abs(step-182)<2 and np.max(abs(ticks-(x0+step*np.arange(26))))<4
# Locate y=100% tick near the nominal value in the full-resolution image.
ys=132+np.argmax(black[132:183,727:764].sum(1))
assert 150<ys<168 and 1985<y0<2015
print('raster axes',x0,step,ys,y0)
for (p,a),(t,y) in D.items():
 if p=='pfs': assert abs(vst(t,y,12)-({'sac':.513,'ctrl':.241}[a]))<.002
 else:
  for i,base in zip([12,18],({'sac':(.889,.764),'ctrl':(.843,.689)}[a])):
   assert abs(vst(t,y,i)-base)<.002
R,G,B=im.transpose(2,0,1)
for (arm,Q) in [('sac',(R-G>75)&(R-B>70)),('ctrl',(B-R>60)&(B-G>40))]:
 for pct in [30,50,70]:
  xx=np.arange(round(x0),round(x0+18*step)+1)
  yy=[]
  for x in xx:
   ymax=y0-40 if x>x0+4*step else ys+380
   loc=np.flatnonzero(Q[ys-12:ymax,x])+ys-12
   yy.append(np.nan if not len(loc) else np.percentile(loc,pct))
  yy=np.array(yy)
  a=np.flatnonzero(np.isfinite(yy))
  yy=np.interp(np.arange(len(yy)),a,yy[a],left=ys)
  yy=median_filter(yy,9)
  tx=(xx-x0)/step
  sy=np.clip((y0-yy)/(y0-ys),0,1)
  ar=lambda T:float(np.trapezoid(np.interp(np.linspace(0,T,20001),tx,sy),dx=T/20000))
  for h in [6,9,12]:
   p=np.linspace(0,h,1201)
   sclip=np.minimum.accumulate(np.interp(p,tx,sy))
   lo=np.diff(p)@sclip[1:]; hi=np.diff(p)@sclip[:-1]
   # A separate rectangle-rule implementation after monotonic projection.
   assert lo-.04<=ar(h)<=hi+.04
   P[arm,pct,h]=ar(h)
  print('policy',arm,pct,'landmark12',np.interp(12,tx,sy)*100,'rmst',*[round(ar(i),4)for i in [6,9,12,15,18]])
for h in [6,9,12]:
 states={}
 for arm in ['sac','ctrl']:
  t,y=D['os',arm]; o=area(t,y,h); p=P[arm,50,h]
  states[arm]=np.array([p,o-p,h-o])
  assert np.all(states[arm]>=0) and abs(sum(states[arm])-h)<1e-10
  print('STATE',h,arm,*(f'{x:.4f}'for x in states[arm]))
 print('DELTA',h,*(f'{x:.4f}'for x in states['sac']-states['ctrl']))
shift=[P['sac',a,12]-P['ctrl',b,12] for a in [30,50,70] for b in [30,50,70]]
print('12-month plot-reading range for the PFS difference:',round(min(shift),4),round(max(shift),4))
assert abs(P['sac',50,12]-9.73)<.02 and abs(P['ctrl',50,12]-6.99)<.02
assert 2.65<min(shift)<max(shift)<2.83
