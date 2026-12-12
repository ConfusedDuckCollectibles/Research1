#!/usr/bin/env python3
from forecast import *
from pathlib import Path

h,p=arr('figure-gw.csv');pl=PchipInterpolator(h,p)
B=json.load(open('GW170817_H0_posterior.json'));b=PchipInterpolator(B['prior'],B['posterior'])
u=sample_curve('icarogw_mltp_spectral.json')
models=['lens-pp.csv','lens-marg7.csv','lens-flat3065.csv','lens-refined.csv']
for item in models:
 if not Path(item).exists():continue
 f=lenspost(item)
 pairs=[]
 for bounds,rs,bw in [((52,115),.993,.9),((54,105),1,1.25),((50,118),.985,.7)]:
  a=np.linspace(*bounds,700);l=np.linspace(.5,1.5,901)
  g=relative(pl(a));bb=relative(b(a*rs));sp=relative(gaussian_kde(u,bw_method=lambda z:bw*z.scotts_factor())(a))
  weights=np.maximum(0,np.nan_to_num(f(75.82*l[:,None]/a[None,:]),nan=0.))
  def w(d):
   return widths(l,trapezoid(weights*d[None,:],a,axis=1))[1]
  pairs.append([w(g**8),w(bb*relative(g/bb)**8),w(bb*sp**8)])
 print(item,*pairs)
# Separate Fisher calculation with only published marginal quantiles:
def ls(q):return (np.log(q[2])-np.log(q[0]))/2
ss=ls(np.quantile(u,[.16,.5,.84]))
sb=ls(quantiles(B['prior'],B['posterior']))
sn=(sb**-2+8*ss**-2)**-.5
print('log-quantile independent Fisher: siren width and combined with 3.65% lens+SN floor',100*sn,100*np.hypot(sn,.0365))
