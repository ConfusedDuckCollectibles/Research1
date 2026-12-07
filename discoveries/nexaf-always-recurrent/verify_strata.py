"""Independent convex piecewise-linear resource-allocation check."""
import csv,sys
from collections import defaultdict
from fractions import Fraction as F

g=defaultdict(lambda:[[],[]])
with open(sys.argv[1],encoding='utf-8-sig') as f:
    for r in csv.DictReader(f,delimiter='\t'):
        a=int(r['Rand_arm'])-1
        x=F(r['af_burden_percent_studyperiod'].strip().replace(',','.'))
        g[r['Strat_senter'],r['Strat_AF_type']][a].append(x)
N=sum(sum(map(len,v)) for v in g.values())

def lower(d,reverse=False):
    initial_m=initial_c=exercise_prev=F(0)
    pieces=[]
    for a,b in g.values():
        w=F(len(a)+len(b),N)
        A=sorted((x for x in a if x>0),reverse=not reverse)
        B=sorted((x for x in b if x>0),reverse=reverse)
        wa,wb=w/len(a),w/len(b)
        p,q=len(A)*wa,len(B)*wb
        exercise_prev+=p
        floor=max(0,p+q-w)
        initial_m+=floor
        left=F(0)
        while left<min(p,q):
            i,j=int(left/wa),int(left/wb)
            right=min((i+1)*wa,(j+1)*wb)
            slope=(A[i]-B[j]) if reverse else (B[j]-A[i])
            if left<floor:
                initial_c+=slope*(min(right,floor)-left)
            if right>max(floor,left):
                pieces.append((slope,right-max(floor,left)))
            left=right
    # Convex within a stratum: slopes are increasing. The globally least
    # costly increment over all strata is obtained by merging sorted slopes.
    target=max(initial_m,exercise_prev-d)
    m,c=initial_m,initial_c
    best=None
    if m>=target and m>0:best=c/m
    for slope,width in sorted(pieces):
        if m<target<m+width and target>0:
            best=(c+slope*(target-m))/target
        m+=width;c+=slope*width
        if m>=target and m>0:best=min(best,c/m) if best is not None else c/m
    if best is None: raise ValueError("infeasible cap")
    return best

want={'.02':(2.28717399,5.95010009),'.04':(.70347327,6.90895481),'.05':(.08590011,7.30258502),'1':(-4.28684011,12.08966915)}
for x,(a,b) in want.items():
    lo,hi=lower(F(x)),-lower(F(x),True)
    assert abs(float(lo)-a)<1e-7 and abs(float(hi)-b)<1e-7
    print(x,f'{float(lo):.8f}',f'{float(hi):.8f}')
assert lower(F('.05144349'))>0>lower(F('.05144351'))
print('Exact rational sign bracket: [5.144349%,5.144351%]')
