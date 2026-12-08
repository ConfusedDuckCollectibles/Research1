from orbit4 import T,transf
from pilot import B
from itertools import combinations
from collections import defaultdict
from hashlib import sha256
def maskints(path): return [int(x,16) for x in open(path)]
base=maskints('masks-1.txt')
pairs=maskints('masks-2.txt')
reps=maskints('masks-2-reps.txt')
msr=sorted(reps,key=int.bit_count)
msp=sorted(pairs,key=int.bit_count)
N=256
# Independent packing recursion with explicit candidate intersection; no FWHT.
b=set(B)
cover=[sum(1<<(x^y) for x in b) for y in range(N)]
C=[sum(1<<x for x in range(N) if (cover[x]>>i)&1) for i in range(N)]
disj=[sum(1<<y for y in range(N) if not cover[x]&cover[y]) for x in range(N)]
F=(1<<N)-1
got=set();num=0
def visit(occupied,rem,chosen):
    global num
    if occupied==F:
        num+=1
        got.add(sum(1<<s for s in range(N) if sum(1-2*((s&x).bit_count()&1) for x in chosen)==0))
        return
    q=F^occupied
    best=0;n=17
    while q:
        i=q.bit_length()-1;q^=1<<i
        opts=rem&C[i];k=opts.bit_count()
        if not k:return
        if k<n:
            best,n=opts,k
            if k==1:break
    while best:
        l=best&-best;x=l.bit_length()-1;best^=l
        visit(occupied|cover[x],rem&disj[x],chosen+(x,))
visit(cover[0],disj[0],(0,))
from orbit4 import D
assert set(D)==got and num==12096
print('independent exact cover count',num,len(got),flush=True)
def bitsfor(fam):
    f=[0]*N
    for k,m in enumerate(fam):
        while m:
            l=m&-m;m^=l
            f[l.bit_length()-1]|=1<<k
    return f
def possible_superset(x,allowed,allf):
    # family indexes whose pair mask contains every bit of x.
    result=allf
    while x and result:
        l=x&-x;x^=l;result&=allowed[l.bit_length()-1]
    return result
def dominates_all(targets,fam):
    # A member of fam must lie inside each target.
    adj=bitsfor(fam); full=(1<<len(fam))-1
    neg=[full^x for x in adj]
    return all(possible_superset(F^x,neg,full) for x in targets)
assert dominates_all(got,base)
print('base domination checked',len(base),flush=True)
assert dominates_all({x&y for x in base for y in base},pairs)
print('pair domination checked',len(pairs),flush=True)
remaining=set(pairs)
for x in reps:
    assert x in remaining
    queue=[x];remaining.remove(x)
    for seed in queue:
        for t in T:
            y=transf(seed,t)
            if y in remaining: remaining.remove(y);queue.append(y)
assert not remaining
print('pair isometric coverage checked',len(reps),flush=True)
A=bitsfor(msp); allp=(1<<len(msp))-1
hit=defaultdict(int)
H={}
for line in open('cert-4.out'):
    i,j,*K=map(int,line.split())
    assert len(K)==len(set(K))==16 and all(0<=x<N for x in K)
    z=sum(1<<x for x in {a^b for a,b in combinations(K,2)})
    assert (z & msr[i] & msp[j])==z
    if z not in H:H[z]=possible_superset(z,A,allp)
    hit[i]|=H[z]
assert all(hit[i]==allp for i in range(len(msr)))
print('all pair groups independently verified',len(msr),len(H),flush=True)
for s in ['masks-1.txt','masks-2.txt','masks-2-reps.txt','cert-4.out']:
    print(s,sha256(open(s,'rb').read()).hexdigest(),flush=True)
