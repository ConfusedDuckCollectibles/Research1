"""Exact reduced resultants for all factor partitions of the listed polynomials."""
import ast
import sympy as S
from itertools import combinations
from pathlib import Path
x=S.symbols('x')
for line in Path('sturm50.out').read_text().splitlines():
 t,_,_,v=line.split(' ',3)
 P=ast.literal_eval(v); got=[]
 for f in P:
  factors=[g for g,e in S.factor_list(S.sympify(f))[1]]
  if len(factors)<2:
   got.append((f,[]));continue
  exps=[]
  for j in range(1,len(factors)):
   for I in combinations(range(len(factors)),j):
    if 0 not in I:continue
    p=S.prod(g for i,g in enumerate(factors) if i in I);q=S.prod(g for i,g in enumerate(factors) if i not in I)
    a,b,g=S.gcdex(p,q,x)
    assert S.expand(a*p+b*q)==1 and g==1
    d=S.ilcm(*[c.q for v in (a,b) for c in S.Poly(v,x).all_coeffs()]);exps.append(d)
  got.append((f,sorted(exps)))
 print(t,got)
 if t=='2':assert sum(1 in d for f,d in got)==3
 if t=='3':assert sum(1 in d for f,d in got)==11
