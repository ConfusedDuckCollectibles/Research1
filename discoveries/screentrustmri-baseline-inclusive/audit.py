"""Audit aggregate arm counts only; no trial participant data."""
from fractions import Fraction
from math import comb,sqrt
from itertools import product

def fisher(a,n,b,m):
    t=a+b
    w=lambda u:comb(n,u)*comb(m,t-u)
    cut=w(a)
    return float(Fraction(sum(w(u) for u in range(max(0,t-m),min(t,n)+1) if w(u)<=cut),comb(n+m,t)))
def show(name,a,n,b,m):
    d=1000*(Fraction(a,n)-Fraction(b,m))
    print(f'{name}: {a}/{n} vs {b}/{m}; RD/1000={float(d):+.4f}; Fisher p={fisher(a,n,b,m):.7f}')
def wilson(a,n):
    p=a/n;z=1.959963984540054;t=1+z*z/n
    c=(p+z*z/(2*n))/t
    h=z*sqrt(p*(1-p)/n+z*z/(4*n*n))/t
    return c-h,c+h
def newcombe(a,n,b,m):
    p,q=a/n,b/m
    lo,hi=wilson(a,n)
    lo2,hi2=wilson(b,m)
    return (1000*(p-q-sqrt((p-lo)**2+(hi2-q)**2)),
            1000*(p-q+sqrt((hi-p)**2+(q-lo2)**2)))
def mh(a,b,c,union):
    # Number in at least two categories is at most the total event count.
    # Use all 7 regions of the three-set Venn diagram explicitly.
    out=set()
    for x,y,z,t in product(range(min(a,b)+1),range(min(a,c)+1),range(min(b,c)+1),range(min(a,b,c)+1)):
        la,lb,lc=a-x-y-t,b-x-z-t,c-y-z-t
        if min(la,lb,lc)<0 or la+lb+lc+x+y+z+t!=union:continue
        out.add((b+c-z-t,la))
    return out
def support(u,v):
    return float(1000*(Fraction(u,663)-Fraction(v,652)))
if __name__=='__main__':
    print('S4 feasible (large-or-node+, interval-only)',mh(2,0,1,3),mh(15,9,2,17))
    show('27m modified-ITT endpoint',3,627,17,652)
    show('27m modified-ITT any diagnosis',11,627,40,652)
    show('baseline-inclusive diagnoses, all randomized',36+11,663,40,652)
    show('post-screen interval diagnoses per randomized',2,663,15,652)
    show('baseline-inclusive node-positive, using S4',3+1,663,2,652)
    show('baseline-inclusive node-positive, using S3 margins only as sensitivity',3+1,663,4,652)
    for v in range(1,10):
        print('baseline contributes',v,'size-or-node events: most favorable RD/1000',f'{support(v+1,11):+.4f}',
              'least favorable control S4 overlap RD/1000',f'{support(v+1,9):+.4f}',
              'best-case Fisher',f'{fisher(v+1,663,11,652):.7f}')
    print('Stage benefit cannot exceed',f'{-support(9,11):.4f}/1000','if 8 size-or-node cases are known at baseline.')
    print('Best-case S4 advanced at +baseline p',fisher(9,663,11,652))
    print('Baseline MRI cancers excluded from primary',36, 'not counted as missing')
    print('False positives/assigned, false positives/scanned', 1000*59/663,1000*59/559)
    print('All-diagnosis Newcombe CI/1000:',newcombe(47,663,40,652))
    print('Most favorable anatomical Newcombe CI/1000:',newcombe(4,663,11,652))

    assert mh(2,0,1,3)=={(1,2)}
    assert mh(15,9,2,17)=={(9,8),(10,7),(11,6)}
    favorable=[(fisher(x,663,y,652),x,y)
               for x in range(4,38) for y in (9,10,11) if x*652<y*663]
    assert min(favorable)[1:]==(4,11)
    print('Minimum feasible Fisher p in MRI-favorable direction:',min(favorable))
