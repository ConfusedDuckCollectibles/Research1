"""Exact observed-count overlap bounds for the FDA's high-risk TIA subgroup."""
from fractions import Fraction as F
from itertools import product

# Each pair contains the reported count of first recorded events early, late.
# Stroke from FDA Figure 6 and Table 57; major bleeding from Table 55/§7.7.1.
A = (323, (16, 10), (7, 4))
P = (325, (9, 24), (0, 4))

def states(row):
    n, (se,sl), (be,bl) = row
    out = []
    for ee,el,le,ll in product(*(range(min(a,b)+1) for a,b in
                                 ((se,be),(se,bl),(sl,be),(sl,bl)))):
        if ee+el>se or le+ll>sl or ee+le>be or el+ll>bl:
            continue
        # First endpoint time across the two margins (one hit per person).
        early=se+be-ee
        late=sl+bl-el-le-ll
        full=early+late
        if full<=n:
            out.append((early,late,full))
    return out

def closed(row):
    n,(se,sl),(be,bl)=row
    return ((max(se,be),min(n,se+be)),
            (max(0,sl-be,bl-se),min(n-max(se,be),sl+bl)),
            (max(se+sl,be+bl),min(n,se+sl+be+bl)))

def compare(a,b):
    xs=list(zip(*states(a)))
    ys=list(zip(*states(b)))
    return tuple(((min(x),max(x)),(min(y),max(y)),
                  (F(min(x),a[0])-F(max(y),b[0]),
                   F(max(x),a[0])-F(min(y),b[0])))
                 for x,y in zip(xs,ys))

r=compare(A,P)
assert tuple(row[0] for row in r)==closed(A)
assert tuple(row[1] for row in r)==closed(P)
for lbl,(t,c,(lo,hi)) in zip(("early first event","later first event","whole follow-up"),r):
    print(f"{lbl}: asundexian {t}, placebo {c}, difference {100*float(lo):+.4f} to {100*float(hi):+.4f} pp")
assert r[0][2][0]>0 and r[1][2][1]<0 and r[2][2][0]<0<r[2][2][1]

# Stress test the small difference in start clocks. Move any of the 11 recorded
# active bleeds across the boundary, holding fixed the reported zero early
# placebo bleeds and both arms' stroke classifications.
shift=[compare((323,(16,10),(x,11-x)),P) for x in range(12)]
early_min=min(h[0][2][0] for h in shift)
late_max=max(h[1][2][1] for h in shift)
assert early_min==F(16,323)-F(9,325)>0
assert late_max==F(21,323)-F(24,325)<0
print(f"arbitrary active bleed retiming: minimum early difference {100*float(early_min):+.4f} pp,"
      f" maximum later difference {100*float(late_max):+.4f} pp")
