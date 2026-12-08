"""Require the same rational bounds for every selected base range."""
import json,sys
from fractions import Fraction as Q
def load(path):
    o=json.load(open(path))
    c,r=Q(o['charge']),Q(o['reserve'])
    assert c<r
    return {(t['lo'],t['hi']):(Q(t['C']),Q(t['R'])) for t in o['cells']}
x,y=map(load,sys.argv[1:3])
assert x==y,[(p,x.get(p),y.get(p)) for p in sorted(set(x)|set(y)) if x.get(p)!=y.get(p)]
print('Every integrated base range matches the reference receipt.')
