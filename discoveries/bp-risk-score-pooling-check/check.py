"""Exact finite example of pooling predicted risks before subgrouping.
No trial records, drug estimates, or medical advice.
"""
from fractions import Fraction as F
from itertools import product
from math import comb

BASE = (F(2,100), F(6,100))
P = (BASE, (F(19,1000), F(3,100)))
M = F(1,3)
K = 5
CUT = F(4,100)

def joint(r, y):
    return tuple((p if y else 1-p) / 2 for p in r)

def closed_form(r, k=K):
    # Marginalize the true unobserved baseline stratum first.
    n = (1-M)/2
    ev = n*r[0]
    for y in (0, 1):
        j = joint(r,y)
        py = sum(j)
        q = j[1]/py
        pin = sum(F(comb(k,h))*q**h*(1-q)**(k-h)
                  for h in range(k+1)
                  if BASE[0]+(BASE[1]-BASE[0])*F(h,k) < CUT)
        z = M*py*pin
        n += z
        ev += y*z
    return n,ev

def enumerate_paths(r, k=K):
    # Enumerate the true latent label, its event, and all completed-label paths.
    n = ev = nwithin = ewithin = F(0)
    for x,y in product((0,1), repeat=2):
        j = joint(r,y)
        wt = j[x]
        if x==0:
            n += (1-M)*wt
            ev += (1-M)*wt*y
            nwithin += (1-M)*wt
            ewithin += (1-M)*wt*y
        for path in product((0,1), repeat=k):
            z = M*wt
            for xi in path: z *= j[xi]/sum(j)
            if sum(BASE[xi] for xi in path)/k < CUT:
                n += z
                ev += y*z
            # Mean frequencies across completed analyses, not averaged scores.
            included = F(sum(xi==0 for xi in path),k)
            nwithin += z*included
            ewithin += z*included*y
    return (n,ev),(nwithin,ewithin)

def main():
    comp,treat = map(closed_form,P)
    for r,pair in zip(P,(comp,treat)):
        ev,w = enumerate_paths(r)
        assert ev==pair
        assert w==(F(1,2),r[0]/2)
    filler_weight = 1-F(1,10)/((comp[0]+treat[0])/2)
    assert (1-filler_weight)*(comp[0]+treat[0])/2==F(1,10)
    # All filler patients are fully observed and have 12% control risk and
    # 11% treatment risk, above the subgroup cutoff in every analysis.
    assert CUT < F(12,100) and 0<filler_weight<1
    raw_control = comp[1]/comp[0]
    raw_treatment = treat[1]/treat[0]
    true_rr = P[1][0]/P[0][0]
    pooled_rr = raw_treatment/raw_control
    assert true_rr==F(95,100)
    assert F(1089,1000)<pooled_rr<F(1091,1000)
    assert abs(comp[0]-treat[0]) < F(1,1000)
    for name,rows,risk in [('control',comp,raw_control),('treatment',treat,raw_treatment)]:
        print(name,'selection_pct',float(rows[0]*100),'event_pct',float(risk*100))
    print('true lower subgroup RR:',float(true_rr))
    print('pooled-score lower subgroup RR:',float(pooled_rr))
    print('true <4% group share, difference from exactly 10% due to mixture:',
          float((1-filler_weight)/2))
    print('filler share for exactly 10% pooled-score subgroup:',float(filler_weight))
    print('missing proportion in pooled subgroup:',
          float(1-F(1,3)/((comp[0]+treat[0])/2)))
if __name__=='__main__':
    main()
