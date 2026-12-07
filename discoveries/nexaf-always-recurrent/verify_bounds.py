"""Independent linear-program check; only aggregate outputs."""
import argparse, csv
from collections import defaultdict
from scipy.optimize import linprog, brentq
import numpy as np

p=argparse.ArgumentParser();p.add_argument("data");f=p.parse_args().data
groups=defaultdict(lambda:[[],[]])
with open(f,encoding="utf-8-sig") as h:
    for row in csv.DictReader(h,delimiter="\t"):
        group=int(row['Rand_arm'].strip())-1
        key=(int(row['Strat_senter'].strip()),int(row['Strat_AF_type'].strip()))
        value=float(row['af_burden_percent_studyperiod'].strip().replace(',','.'))
        groups[key][group].append(value)

def prepare(stratified):
    if stratified: use=list(groups.values())
    else: use=[[[x for arms in groups.values() for x in arms[j]] for j in range(2)]]
    n=sum(sum(map(len,a)) for a in use)
    costs=[]; u=[]; rows=[]; eprev=0; lower=0
    for a,b in use:
        w=(len(a)+len(b))/n
        ap=[x for x in a if x>0];bp=[x for x in b if x>0]
        start=len(costs)
        costs.extend([-x for x in ap]+bp)
        u.extend([w/len(a)]*len(ap)+[w/len(b)]*len(bp))
        rows.append((start,start+len(ap),len(costs),w*max(0,len(ap)/len(a)+len(bp)/len(b)-1)))
        eprev+=w*len(ap)/len(a)
        lower+=w*(max(0,len(ap)/len(a)-len(bp)/len(b)))
    N=len(costs)
    # Charnes-Cooper: scale original retained masses by inverse pooled
    # always-recurrent prevalence. The last LP variable is inverse prevalence.
    eq=np.zeros((len(rows)+1,N+1));ineq=np.zeros((N+1+len(rows),N+1))
    for j,(a,b,c,m_min) in enumerate(rows):
        eq[j,a:b]=1;eq[j,b:c]=-1;eq[-1,a:b]=1
        ineq[N+j,a:b]=-1; ineq[N+j,-1]=m_min
        ineq[-1,a:b]=-1
    ineq[:N,:N]=np.eye(N);ineq[:N,-1]=-np.array(u)
    rhs=[0]*len(rows)+[1]
    def limits(cap):
        ineq[-1,-1]=eprev-cap
        kwargs=dict(A_eq=eq,b_eq=rhs,A_ub=ineq,b_ub=np.zeros(len(ineq)),bounds=(0,None),method='highs')
        left=linprog(costs+[0],**kwargs);right=linprog([-x for x in costs]+[0],**kwargs)
        if not (left.success and right.success):raise ValueError(left.message)
        return left.fun,-right.fun
    return lower,limits

for strata in [False,True]:
    least,lim=prepare(strata)
    print("stratum standardization" if strata else "pooled",f"minimum feasible cap {least:.8f}")
    for c in sorted(set([least,.02,.03,.04,.05,.1,1])):
        if c+1e-12<least:continue
        lo,hi=lim(c)
        print(f"{c:.8f} {lo:.8f} {hi:.8f}")
    if lim(least)[0]>0:
        print("Plug-in sign reversal threshold",f"{100*brentq(lambda b:lim(b)[0],least,.1):.8f}%")
    if not strata:
        assert abs(lim(0)[0]-2.56592521309)<1e-8
        assert abs(lim(1)[0]+6.12624058374)<1e-8
        assert abs(brentq(lambda b:lim(b)[0],0,.1)-.04029543)<1e-8
