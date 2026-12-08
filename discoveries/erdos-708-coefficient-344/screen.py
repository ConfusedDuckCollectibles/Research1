import argparse,sys
from concurrent.futures import ProcessPoolExecutor,as_completed
from fractions import Fraction as Q
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent/'upstream/anc'))
import check_six_prefix as s
def setup(c,cut):
 s.MODULUS_CUTOFF=cut
 s.C=c
 # Any higher H makes the low-mass analysis weaker. Round up with exact arithmetic.
 h=Q(1)
 while s.large_mass_lower(c,h,Q(cut,cut+1))<=1:
    h+=Q(1,100000)
 s.H=h
 return h
def run(t):
 c,l,r,cut=t
 h=setup(c,cut)
 print('Run',str(c),str(h),l,r,flush=True)
 o=s.cover(l,r)
 print('RESULT',c,h,l,r,*(str(x) for x in o),float(o[0]),float(o[1]),flush=True)
 return o
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('coeff');p.add_argument('--windows',default='0-25,25-45,45-52,52-55,55-67,67-100');p.add_argument('--jobs',type=int,default=4);p.add_argument('--cutoff',type=int,default=9880);a=p.parse_args()
 c,cut=Q(a.coeff),a.cutoff;h=setup(c,cut);print('coefficient',c,'optimized H',h,flush=True)
 assert s.large_mass_lower(c,h,Q(cut,cut+1))>1
 if cut==9880:
    s.small_count()
 else:
    import re
    log=Path('quotient-three.log').read_text()
    evidence=[int(m) for m in re.findall(r'^checked (\d+) cores',log,re.M)]
    assert max(evidence,default=0)>=cut-1, (cut,evidence)
 assert sum(Q(1,p*p) for p in s.EXP.PRIMES if p<=499)+Q(1,998)<s.SQUARE_SUM
 assert all((1-lim)*s.EXP.exp_bounds(lim*t)[0]>=1 for lim,t in s.UNION_STEPS)
 assert s.EXP.PRIMORIAL[6]>170**2 and s.EXP.PRIMORIAL[6]>13**4
 assert s.cutoff_and_tail(Q(0),Q(0),s.D,h,True)[1]<1
 print('checked preamble',flush=True)
 windows=[tuple(map(int,w.split('-'))) for w in a.windows.split(',')]
 C,R,n=Q(0),Q(0),0
 with ProcessPoolExecutor(max_workers=a.jobs) as p:
    fut=[p.submit(run,(c,*w,cut)) for w in windows]
    for f in as_completed(fut):
        q,r,k=f.result();C+=q;R+=r;n+=k
 print('TOTAL',c,h,n,float(C),float(R),C<R)
 print('EXACT',C,R)
