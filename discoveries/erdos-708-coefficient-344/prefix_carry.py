"""Piecewise rational bound on the overlap of lower and preceding profiles."""
from fractions import Fraction as Q
from inspect import getsource
PRIMES=(2,3,5,7,11,13,17,19)
def lines_for(b,carry):
    # The earlier method gives C <= 0.453 b less known small reciprocals.
    masks=((),(2,),(3,),(2,3))
    candidates=[m for m in masks if b*(Q(453,1000)-sum(Q(1,p*p) for p in m))==carry]
    assert len(candidates)==1
    excluded=candidates[0]
    primes=[p for p in PRIMES if p not in excluded]
    return [(carry,Q(0))]+[
        (b*sum(Q(q-p,q*p*p) for p in primes if p<q),Q(1,q))
        for q in primes]
def lower_envelope(b,carry,right):
    lines=lines_for(b,carry)
    nodes={Q(0),right}
    for a,m in lines:
        for b1,m1 in lines:
            if m!=m1:
                t=(b1-a)/(m-m1)
                if 0<t<right:nodes.add(t)
    bundle=[]
    for l,r in zip(sorted(nodes),sorted(nodes)[1:]):
        x=(l+r)/2
        decay=min(lines,key=lambda z:z[0]+z[1]*x)
        if bundle and bundle[-1][2:]==decay:
            bundle[-1]=(bundle[-1][0],r,*decay)
        else:bundle.append((l,r,*decay))
    return bundle

def install(s):
    if getattr(s,'_carry_cap_refined',False):return
    original=getsource(s.verify)
    key='    probability = selection(w.ell,w.top,w.a0,w.rank,w.rate,True)'
    assert original.count(key)==1
    opt='''    if refinements:
        segments=lower_envelope(w.b,w.carry,w.mass)
        if segments:
            improved=max(segment(l,r,w.mass+intercept,1-slope)
                         for l,r,intercept,slope in segments)
            peak=min(peak,improved)
'''
    s.__dict__['lower_envelope']=lower_envelope
    exec(compile(original.replace(key,opt+key),'<rational carry envelope>','exec'),s.__dict__)
    s._carry_cap_refined=True
