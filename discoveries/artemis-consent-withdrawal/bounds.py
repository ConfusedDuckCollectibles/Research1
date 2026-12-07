"""Retaining consent-withdrawal cases through the landmark: KM bound."""
from math import log,ceil
from itertools import combinations
from fractions import Fraction
# Round toward less favorable separation using whole printed 0.1 pp precision.
control=.4335
treatment=.6445
K=15
Rnext=27
p=Rnext/(Rnext+K)
print(f"Control upper after retaining 15 withdrawals as alive through 12 months: {100*control**p:.3f}%")
print(f"Residual treatment-minus-control estimate lower bound: {100*(treatment-control**p):.3f} pp")
need=Rnext*(log(control)/log(treatment)-1)
print(f"Number of maximally favorable withdrawals needed before this conservative test can fail: {ceil(need)}")
conditional=(216*.433+15)/231
print(f"Illustrative if all 15 withdrew before any event and the rest have unchanged 12-month status estimate: {100*conditional:.3f}%")
# Independent exhaustive arithmetic on small risk-set patterns, tie-free.
# Bound applies to ties too, via the integral proof in README.
for n in range(4,10):
 for R in range(1,n):
    for D in range(1,n-R+1):
      for where in combinations(range(n-R),D):
       old=new=Fraction(1)
       for t in where:
          r=n-t
          old*=Fraction(r-1,r)
          new*=Fraction(r+K-1,r+K)
       assert new**(R+K)<=old**R
print("Small risk-set exact checks pass.")
