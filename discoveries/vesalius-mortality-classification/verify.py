from fractions import Fraction as F
from itertools import product
NT,NP=6129,6128
CVT,CVP=156,195
OT,OP=229,268
UT,UP=49,76
DT,DP=434,539
assert CVT+OT+UT==DT and CVP+OP+UP==DP
SCT,SCP=87-39,87-47  # excluded from the witnessed/arrest-only sudden-death analysis
MT,MP=674,834
def rd(t,p):return F(t,NT)-F(p,NP)
def fmt(r):return f'{100*r:+.5f}'
def run(label,ct,cp,ot,op,ut,up):
    print(label,'treatment, placebo ambiguous pools',ut,up)
    for name,t,p,a,b in [('CV',ct,cp,ut,up),('non-CV',ot,op,ut,up)]:
        bounds=rd(t,p+b),rd(t+a,p)
        rev=[(F(x,a)-F(y,b),x,y) for x,y in product(range(a+1),range(b+1))
             if rd(t+x,p+y)>=0]
        if rev:
            gap,*w=min(rev)
            # Linear exact continuous relaxation: if less frequent arm has
            # smaller pool, optimal baseline fraction in placebo is zero.
            slope=F(b,NP)/F(a,NT)
            assert slope>1
            g0=-rd(t,p)/F(a,NT)
            assert gap>=g0
            print(name, 'sharp crude RD (pp)',*[fmt(v) for v in bounds],
                  'smallest arm gap (pp)',fmt(gap),'reassignment (T,P)',*w,
                  'continuous relaxation',fmt(g0))
        else:print(name,'sharp crude RD (pp)',*[fmt(v) for v in bounds], 'never changes sign')
        assert min(rd(t+x,p+y) for x,y in product(range(a+1),range(b+1)))==bounds[0]
        assert max(rd(t+x,p+y) for x,y in product(range(a+1),range(b+1)))==bounds[1]
    identity=[rd(ct+x,cp+y)+rd(ot+ut-x,op+up-y)
              for x,y in product(range(ut+1),range(up+1))]
    assert set(identity)=={rd(DT,DP)}
run('Undetermined only',CVT,CVP,OT,OP,UT,UP)
run('Undetermined plus sudden death subset',CVT-SCT,CVP-SCP,OT,OP,UT+SCT,UP+SCP)
print('All-cause crude RD (pp)',fmt(rd(DT,DP)))
print('Number gap in unknown deaths as fraction of total gap:',F(UP-UT,DP-DT))
def ratio(n,m,y,j):return F(j,m)/F(y-j,n-m)
def possible(n,m,y):
    return [j for j in range(1,min(m,y)) if 2<=ratio(n,m,y,j)<=6]
a,b=possible(NT,MT,OT),possible(NP,MP,OP)
print('Overlap ranges under illustrative crude RR in [2,6]:',min(a),max(a),min(b),max(b))
for t,p in [(65,65),(46,85)]:
    assert t in a and p in b
    print('Witness overlaps, same marginals:',t,p,
          'within-arm crude risks ratio:',f'{ratio(NT,MT,OT,t):.5f}',f'{ratio(NP,MP,OP,p):.5f}',
          'arm gap among overlapping entries:',p-t)
