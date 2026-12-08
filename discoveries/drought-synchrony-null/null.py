from math import comb
from fractions import Fraction
import numpy as np
from scipy.stats import hypergeom
def exact(P,k):
 N=2184; k0=4
 exact=Fraction(1)-Fraction(comb(P-k0,k0),comb(P,k0))
 return exact
N=2184; B=4096; k=218
q=int(hypergeom.ppf(.99,N,k,k))
# Fixed-margin annual-block model (42 independent blocks with four selected in each region)
p0=exact(42,4)
q0=int(hypergeom.ppf(.99,N,208,208));assert q0<52
print('annual-block exact',q0,float(p0),p0)
for gen in (np.random.PCG64,np.random.MT19937):
 rng=np.random.Generator(gen(1614))
 for w in [1,4,13,26,52]:
  u=rng.normal(size=(2,B,N+w-1))
  cs=np.pad(np.cumsum(u,axis=-1),((0,0),(0,0),(1,0)))
  x=cs[:,:,w:]-cs[:,:,:-w]
  z=x<=np.partition(x,k-1,axis=-1)[:,:,k-1,None]
  assert np.all(z.sum(-1)==k)
  t=(z[0]&z[1]).sum(-1)
  rows=np.fft.irfft(np.fft.rfft(z[0])*np.fft.rfft(z[1]).conj(),n=N)
  r=np.rint(rows).astype(np.int16)
  assert np.all(r[:,0]==t)
  p=(r>=t[:,None]).mean(1)
  print(gen.__name__,w,q,round((t>q).mean(),6),round((p<=.01).mean(),6),round(np.median(r.max(1)),3))
