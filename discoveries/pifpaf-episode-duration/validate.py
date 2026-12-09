"""Independent permutation implementation; censoring and health-care use thought experiments."""
from math import sqrt
import numpy as np
from itertools import product
from fractions import Fraction as Q
from durations import T,C,N,bt,bc,scan
rng=np.random.default_rng(17598)
n=600000
a,b=np.asarray(bt),np.asarray(bc)
pool=a+b
x=rng.multivariate_hypergeometric(pool,T,size=n)[:,:6].cumsum(1)
k=pool[:-1].cumsum()
sc=sqrt(N-1)/np.sqrt(T*C*k*(N-k))
z=np.abs(N*x-T*k)*sc
cut=np.abs(N*a[:-1].cumsum()-T*k)*sc
for label,q,test in [('5','secondary',slice(0,5)),('6','all',slice(None))]:
    frac=(z[:,test].max(1)>=cut[test].max()-1e-12).mean()
    e=float(scan(set(range(1,6)) if label=='5' else set(range(6))))
    se=sqrt(e*(1-e)/n)
    assert abs(frac-e)<=4*se
    print(q, 'Monte Carlo global estimate',frac,'SE',se,'exact',e)
# Sharp Fréchet bounds using only separate table events (one event/person assumed
# for illustrative bounds; table rates are incidence, not binomial estimates).
for aa,bb in [([10,1,11],[12,5,11]),([10,1],[12,5])]:
    lo=100*(Q(max(aa),T)-Q(sum(bb),C))
    hi=100*(Q(sum(aa),T)-Q(max(bb),C))
    print('any of events under arbitrary overlap, if events are patient counts',float(lo),float(hi))
