"""Checks on published KELT-20b line centroids, not a spectra re-reduction."""
from math import pi,hypot,sqrt
from itertools import product
import numpy as np
from scipy.optimize import minimize_scalar, minimize
from scipy.stats import norm
data=[
 ('Ca',-3.5,.2,4.07,.94),('Mg',-4.7,.3,-.61,.37),
 ('V',-3.1,.2,5.80,.54),('Fe strong',-4.2,.5,.63,.60),
 ('Fe weak',-3.2,.2,5.81,.46),('Cr strong',-3.8,.3,2.3,2.8),
 ('Cr weak',-3.1,.1,4.76,1.91)]
y=np.array([q[3] for q in data]);s=np.array([q[4] for q in data])
p=np.array([q[1] for q in data]);xerr=np.array([q[2] for q in data])
day=86400;period=3.47410042;radius=1.735;Rj=71492
vc=2*pi*Rj*radius/(day*period)
v2=lambda r:4*pi*Rj*r/(day*period)
sig_r=.0725
def contrast(i,j):
 d=y[i]-y[j];se=hypot(s[i],s[j])
 print(data[i][0],'minus',data[j][0],d,'nominal independent sigma',se,
       'min. residual after rotation',d-2*vc,'one-sided z', (d-2*vc)/hypot(se,v2(sig_r)))
 return d
print('equatorial surface speed',vc,'two-limb signed span',v2(radius),'span radius percentile range',v2(radius-.075),v2(radius+.070))
d=contrast(4,3); contrast(4,1); contrast(6,5)
print('Fe limb mixture difference at central radius',d/(2*vc))
print('Fe two line pressure gap modeled range',p[4]-p[3]-xerr[4]-xerr[3],p[4]-p[3]+xerr[4]+xerr[3])
# Shared velocity zero-point and arbitrary centroid weighting of the two limbs.
for width in (2.4,4.8,v2(radius),v2(radius+.070)):
 def score(low):
  return np.sum(((y-np.clip(y,low,low+width))/s)**2)
 fit=minimize_scalar(score,bounds=(-10,10),method='bounded',options={'xatol':1e-12})
 events=sorted(set(y.tolist()+(y-width).tolist()));scores=[]
 for low,high in zip(events,events[1:]):
  t=(low+high)/2; mask=(y<t)|(y>t+width); w=1/s[mask]**2
  if len(w):scores.append(score(np.clip(np.sum(w*((y-width*(y>t+width))[mask]))/sum(w),low,high)))
  else:scores.append(0.)
 assert np.isclose(fit.fun,min(scores),atol=1e-8)
 print('allowed signed span',width,'best common lower endpoint',fit.x,'minimum independent-errors chi-square',fit.fun)
def wls(xs,yi,si):
 w=1/si**2; xm=(w@xs)/sum(w); ym=(w@yi)/sum(w)
 return ((w*(xs-xm))@(yi-ym))/((w*(xs-xm))@(xs-xm))
ids=[[i for i in range(7) if i!=6],[i for i in range(7)],[0,1,2,4,5],[0,2,3,4,5]]
for ID in ids:
 x,yy,ss,ee=[a[ID] for a in (p,y,s,xerr)]
 slopes=[wls(x+ee*np.array(sg),yy,ss) for sg in product([-1,1],repeat=len(x))]
 fit=wls(x,yy,ss)
 print('slope',ID,fit,'pressure corner slopes',min(slopes),max(slopes))
# Rotation-only variance bound for any distributions with common support [-V,V]
# and a shared nonrotational centroid. Sharp: distributions supported at endpoints.
for r in (radius,radius+.070):
 V=v2(r)/2
 for q in (d,d-hypot(s[4],s[3])):
  delta=q/(2*V)
  var=V**2-(q-V)**2
  assert q>V and q<=2*V
  assert abs(var-(2*V-q)*q)<1e-11
  print('Fe radius',r,'gap',q,'limb-weight separation',delta,'each rotation-only sd ceiling',sqrt(var))
# Robust sign across the whole rectangular pressure domain, not just corner slopes:
# the positive denominator only rescales the affine-x covariance numerator.
for ID in ids:
 x,yy,ss,ee=[a[ID] for a in (p,y,s,xerr)]
 w=1/ss**2; coefficient=w*(yy-(w@yy)/sum(w))
 minimum=coefficient@x-np.abs(coefficient)@ee
 corners=min(coefficient@(x+ee*np.array(sg)) for sg in product((-1,1),repeat=len(x)))
 assert np.isclose(minimum,corners) and minimum>0
 print(ID,'pressure-range robust positive covariance margin',minimum)
