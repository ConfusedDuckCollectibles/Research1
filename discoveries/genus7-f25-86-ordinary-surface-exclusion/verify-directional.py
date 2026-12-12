#!/usr/bin/env python3
"""Verify singularity for every hit by directional local expansions."""
import importlib.util
s=importlib.util.spec_from_file_location('o','ord-surface-eval.py')
o=importlib.util.module_from_spec(s);s.loader.exec_module(o)
def norm(x):
    c=next(a for a in x if a)
    return [o.M[a][o.I[c]] for a in x]
def mv(z):
    a,b=z
    return [a%25,a//25%25,a//625,b%25,b//25%25,b//625]
hits=[mv(list(map(int,line.split()))) for line in open('primary.hits')]
assert len(hits)==712 and len({tuple(v) for v in hits})==len(hits)
D=[]
for P,Q in o.all_points:
    k=(P==o.b1(Q))+(P==o.b2(Q))
    v=[o.dot(o.row(P,Q,k),x) for x in o.base]
    xp=o.vals(P,7,4);yq=o.vals(Q,15,4)
    rows={}
    for slope in [0,1,2,3,4,5,6,7,8]:
        sy=[[o.mul(o.pw(slope,i),y[i]) for i in range(4)] for y in yq]
        def same_dir(j):
            return [o.sf(o.mul(a[i],b[j-i]) for i in range(j+1)) for a,b in o.product(xp,sy)]
        val=[o.dot(same_dir(k),x) for x in o.base]
        if not any(val):continue
        assert norm(val)==norm(v)
        der=[o.dot(same_dir(k+1),x) for x in o.base]
        rows[slope]=der
        if len(rows)==2:break
    assert len(rows)==2
    D.append((v,*rows.values()))
cert=[]
for y in hits:
    at=[i for i,(v,a,b) in enumerate(D) if not o.dot(y,v)]
    assert len(at)==86
    ob=[i for i in at if not (o.dot(y,D[i][1]) or o.dot(y,D[i][2]))]
    assert ob
    cert.append(len(ob))
print('directional singular certificate:',len(cert),'sections; rational singular-point multiplicities',sorted(o.Counter(cert).items()))
