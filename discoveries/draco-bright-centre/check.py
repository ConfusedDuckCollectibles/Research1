"""Independent integer radial counts, and a synthetic power limit for central depletion."""
import csv,math, numpy as np
from scipy.stats import binom, binomtest
from scipy.integrate import quad
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()):
 from central import color_fit, center, qual, t
 from holdout import rp, fit, models
R=[]
for q in csv.DictReader(open('gaia-esa.csv')):
 try:
  ra,dec,u,v,su,sv,k,p,sp,m,c,r=[float(q[n]) for n in
  ('ra','dec','pmra','pmdec','pmra_error','pmdec_error','pmra_pmdec_corr','parallax','parallax_error','phot_g_mean_mag','bp_rp','ruwe')]
 except ValueError:
  continue
 if not all(map(math.isfinite,(ra,dec,u,v,su,sv,k,p,sp,m,c,r))):continue
 U=(u-.042)/math.hypot(su,.028);V=(v+.188)/math.hypot(sv,.028)
 if not (r<1.4 and (U*U+V*V-2*k*U*V)/(1-k*k)<6 and abs(p+.017)<3*sp and 16.5<=m<20.25 and abs(c-(color_fit[0]*m+color_fit[1]))<.18):continue
 rr=60*math.hypot((ra-center[0])*math.cos(math.radians(center[1])),dec-center[1])
 R.append(rr)
ct=sum(r<=3 for r in R); ot=sum(3<r<=6 for r in R)
assert (len(R),ct,ot)==(817,117,210)
print('independent csv loops',len(R),ct,ot)
# For a particular brightness-selected model, predict held-out counts from
# outer fit. Draw 500 Poisson realizations for fit error. Include both
# counting uncertainty and fit uncertainty in the held-out contrast.
gen=np.random.default_rng(1714)
for c in (center,(260.0517,57.9153)):
 for ell in (False,True):
  rr=rp(c,ell)[qual&t]
  lo,hi=3,36
  n,p,_,s,b=fit(rr,models['Plummer'],lo,hi)
  tail=np.sort(rr[(rr>=lo)&(rr<hi)])
  G=lambda lim: s*s/2*lim*lim/(s*s+lim*lim)+b*lim*lim/2
  p2=len(tail)*G(lo)/(G(hi)-G(lo))
  assert abs(p2-p)<1e-8
  estimates=[]
  for _ in range(300):
   q=int(gen.poisson(len(tail)))
   sim=gen.choice(tail,size=q,replace=True)
   estimates.append(fit(sim,models['Plummer'],lo,hi)[1])
  nupper=sum(gen.poisson(y)>=n for y in estimates)/len(estimates)
  print(c,ell,'held count',n,'fitted outside prediction',p,'fit uncertainty (bootstrap percentiles)',np.quantile(estimates,[.025,.975]),'P replicated count >= observed',nupper)
# Illustrative expected power for a radial slope only within a 3' hole.
# Under the toy model density is ~r^gamma within the hole, normalized
# continuously to an outer flat profile at 3'. This is NOT a prediction of
# the published multi-parameter Zhao profile and is just a feasibility test.
for inner in (1,2,3):
 base= (inner/(2*inner))**2
 nn=sum(r<=2*inner for r in R)
 foreach_inner=2/(2+.36)*inner**2
 q=foreach_inner/(foreach_inner+3*inner**2)
 critical=[i for i in range(nn+1) if binom.cdf(i,nn,base)<=.05]
 print(inner,nn,'illustrative one-sided power',binom.cdf(max(critical,default=-1),nn,q))
