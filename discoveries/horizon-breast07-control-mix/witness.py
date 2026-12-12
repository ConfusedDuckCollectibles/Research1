"""Exact sensitivity benchmark (no patient data, no model fitting)."""
from fractions import Fraction as F
from itertools import product

n = 387
margins = tuple(F(i,n) for i in (209,200,121))
bits = list(product((0,1),repeat=3))  # HR+, de novo, PIK3CA-mutant
source = [F(1) for _ in bits]
for i, row in enumerate(bits):
    for a,p in zip(row,margins): source[i] *= p if a else (1-p)

known = {0:F(1,4),1:F(1,4),2:F(3,4),7:F(1,4)}
missing = [i for i in range(8) if i not in known]
columns = [[1]*8]+list(zip(*bits))
overall = F('.520')
positive = [F(v) for v in ('.54796','.57601','.40695')]
rhs = [overall]+[p*v for p,v in zip(margins,positive)]

matrix = [
    [source[i]*x[i] for i in missing]+[y-sum(source[i]*x[i]*s for i,s in known.items())]
    for x,y in zip(columns,rhs)
]
for k in range(len(matrix)):
    ix=next(i for i in range(k,len(matrix)) if matrix[i][k])
    matrix[k],matrix[ix]=matrix[ix],matrix[k]
    matrix[k]=[z/matrix[k][k] for z in matrix[k]]
    for i in range(len(matrix)):
        if i!=k: matrix[i]=[a-matrix[i][k]*b for a,b in zip(matrix[i],matrix[k])]

risk=dict(known)
risk.update({i:row[-1] for i,row in zip(missing,matrix)})
risk=[risk[i] for i in range(8)]
assert all(F(1,4)<=u<=F(3,4) for u in risk)
dot=lambda x,y:sum(a*b for a,b in zip(x,y))
assert [sum(c*s*y for c,s,y in zip(col,source,risk)) for col in columns] == rhs

vertex=[F(k,n) for k in (178,0,0,0,9,0,79,121)]
assert [dot(c,vertex) for c in columns] == [F(1),*margins]
horizon=F('.353')
mix=(overall-horizon)/(overall-dot(vertex,risk))
assert 0<mix<1
target=[(1-mix)*s+mix*v for s,v in zip(source,vertex)]
assert all(t>0 for t in target)
assert [dot(c,target) for c in columns] == [F(1),*margins]
assert dot(target,risk) == horizon
print("Shared joint-stratum PFS:", [round(float(x),6) for x in risk])
print("Reference case mix:", [round(float(x),6) for x in source])
print("Alternative case mix:", [round(float(x),6) for x in target])
print("Identical one-way case mixes:", [round(float(x),6) for x in margins])
print("Control PFS, reference then alternative:",float(dot(source,risk)),float(dot(target,risk)))

# Rounded rates are enough to uniquely recover the endocrine-exposed count.
nplus=209
plausible=[x for x in range(nplus+1) if F('.3825')<=F(x,nplus)<F('.3835')]
assert plausible==[80]
gap=F('.521')-F('.353')
converted=gap/F(80,n)
assert F('.81') < converted < F('.82')
print(f"Endocrine-only, same-mix benchmark: {float(converted):.1%} of the ever-exposed group")
