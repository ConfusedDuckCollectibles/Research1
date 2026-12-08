from pathlib import Path
from fractions import Fraction as Q
from hashlib import sha256
from zipfile import ZipFile
from screen import setup
import check_six_prefix as s
assert sha256(Path('source').read_bytes()).hexdigest()=='6c5e3bce7882b54bf1a5ed05725342f4dd9c552c6c69a0a39a633716f3ab26ea'
with ZipFile('source') as z:
    inputs=[n for n in z.namelist() if n.startswith('anc/') and n.endswith('.py')]
    assert len(inputs)==10
    for n in inputs:assert Path('upstream',n).read_bytes()==z.read(n),n
c=Q(86,25); h=setup(c,9880)
assert (h,s.D,s.RECEIVER)==(Q(25649,25000),Q(1,256),(Q(23,40),Q(2,3)))
assert Q(17,5)<=c<Q(7,2) and (7-c)/7<Q(23,40)<Q(2,3)<2*(c-3)
assert (c-3)*32>1 and (c-2-Q(17,16))*32>2
q=c-1-Q(27,25)*s.D
assert (q-1)*256>1 and (q-Q(17,16)*(1+Q(27,25)*s.D))*256>1
a=s.large_mass_lower(c,h,Q(9880,9881)); b=s.cutoff_and_tail(Q(0),Q(0),s.D,h,True)[1]
assert a>1 and b<1
assert sum(Q(1,p*p) for p in s.EXP.PRIMES if p<=499)+Q(1,998)<s.SQUARE_SUM
assert all((1-lim)*s.EXP.exp_bounds(lim*t)[0]>=1 for lim,t in s.UNION_STEPS)
assert s.EXP.PRIMORIAL[6]>170**2 and s.EXP.PRIMORIAL[6]>13**4
s.small_count()
print('Inputs pinned; high-mass comparison:',float(a),'capped-tail comparison:',float(b))
