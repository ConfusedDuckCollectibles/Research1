#!/usr/bin/env python3
"""Aggregate-only exact policy contrasts; no prescription or patient data."""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import csv

def recover(p,n):
    """Find the unique count consistent with a printed one-decimal percent."""
    x=F(p)
    cand=[a for a in range(n+1) if abs(F(100*a,n)-x)<F(1,20)]
    assert len(cand)==1,(p,n,cand)
    return cand[0]
T={}
for row in csv.DictReader(Path(__file__).with_name("aggregates.csv").open()):
    n=int(row['n_direction']);m=int(row['n_error'])
    key=tuple(row[x] for x in ("initial","branch","style"))
    assert key not in T
    e=F(row['mean_absolute_pct_error'])
    if row['toward_pct']:
        tp,am=[recover(row[x],n) for x in ('toward_pct','away_pct')]
        assert tp+am<=n
    else:
        assert row['branch']=='keep'
        tp=am=0
    T[key]={'e':e,'n':n,'m':m,'d':{-1:am,0:n-tp-am,1:tp}}
def loss(state,branch,style):
    return T[(state,branch,style)]['e']
def direction(state,branch,style):
    return T[(state,branch,style)]['d']
def net(d):return d[1]-d[-1]
def nfmt(x):return f'{float(x):.4f}'
def percent(x):return f'{100*float(x):.2f}%'
def arm(s,policy):
    b={'keep':'no_followup','fresh':'fresh','neutral':'neutral'}[policy]
    return loss(s,policy,b),direction(s,policy,b)
def mixture(style,q,h):
    good=loss('near','counterproductive',style)
    helpful=loss('off','helpful',style)
    harmful=loss('off','counterproductive',style)
    return (1-q)*good+q*(h*helpful+(1-h)*harmful)
def bench(q,b):
    return (1-q)*arm('near',b)[0]+q*arm('off',b)[0]
def helpful_cutoff(style,q,b):
    floor=mixture(style,q,0)
    swing=floor-mixture(style,q,1)
    assert swing>0
    return (floor-bench(q,b))/swing
def trigger_cutoff(style,h,b):
    cost=loss('near','counterproductive',style)-arm('near',b)[0]
    benefit=arm('off',b)[0]-(h*loss('off','helpful',style)+(1-h)*loss('off','counterproductive',style))
    assert cost>0
    if benefit<=0:return None
    return cost/(cost+benefit)
def selected_net(d,k,high=False):
    assert 0<=k<=sum(d.values())
    total=0
    for score,count in sorted(d.items(),reverse=high):
        a=min(k,count)
        total+=score*a;k-=a
    assert not k
    return total
def exact_bounds(style,k):
    h=direction('off','helpful',style);w=direction('off','counterproductive',style)
    n=sum(h.values());assert n==sum(w.values())==274
    return tuple(selected_net(h,k,b)+selected_net(w,n-k,b) for b in (False,True))
def first_k(style,target):
    cand=[k for k in range(275) if exact_bounds(style,k)[0]>target]
    assert cand==list(range(cand[0],275))
    return cand[0]
def frechet(na,nb,n):return max(0,na+nb-n),min(na,nb)

if __name__=='__main__':
    q=F(266,505+266)
    print('Table-2 selected error-evaluable mixture, initially outside study threshold:',percent(q))
    print('Comparator means in selected mixture:',*(f'{b}={nfmt(bench(q,b))}' for b in ('keep','fresh','neutral')))
    for style in ('lab','direct','hedged'):
        h=direction('off','helpful',style)
        a=direction('near','counterproductive',style)
        fresh=net(arm('near','fresh')[1])+net(arm('off','fresh')[1])
        t=net(a)+net(h)
        print(style,'oracle helpful all off:',nfmt(mixture(style,q,1)),'mean error; direction net',t,'of 779 vs fresh',fresh)
        print('  helpful fraction among off at sample mixture, keep/fresh:',
              *(percent(helpful_cutoff(style,q,b)) for b in ('keep','fresh')))
        for h0 in (F(1),F(3,4),F(1,2)):
            c=trigger_cutoff(style,h0,'fresh')
            print('  against fresh mean, helpful fraction',percent(h0),'needed wrong-case trigger precision',
                  percent(c) if c is not None else 'unattainable')
        for outcome in (0,net(arm('off','fresh')[1])):
            k=first_k(style,outcome)
            print('  arbitrary allocation: helpful needed to beat directional net',outcome,
                  f'{k}/274',percent(F(k,274)),'bounds',exact_bounds(style,k))
    n=505
    lab,direct,hedged=[direction('near','counterproductive',s)[-1] for s in ('lab','direct','hedged')]
    neutral=direction('near','neutral','neutral')[-1]
    fresh=direction('near','fresh','fresh')[-1]
    print('near: away overlaps direct/hedged',frechet(direct,hedged,n),'at least triple',max(0,lab+direct+hedged-2*n))
    print('near: hedged away but comparator not away, minimum: neutral',max(0,hedged-neutral),
          'fresh',max(0,hedged-fresh))
