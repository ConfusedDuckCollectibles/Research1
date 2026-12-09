"""Independent finite-allocation simulation; not a stopping-adjusted trial test."""
import numpy as np
q=np.array([17,22,9,16,16,14,49])
a=np.cumsum([8,7,6,9,8,6,31])[:-1]
k=np.cumsum(q)[:-1]
dist=np.sqrt(k*(143-k))
stat=(a*143-k*75)/dist
x=np.random.default_rng(97888).multivariate_hypergeometric(q,75,size=500000).cumsum(axis=1)[:,:6]
sim=(143*x-75*k)/dist
p=(np.abs(sim).max(axis=1)>=abs(stat).max()-1e-10).mean()
print('Independent two-sided cutoff scan tail proportion:',p)
assert abs(p-.1532263)<.002
