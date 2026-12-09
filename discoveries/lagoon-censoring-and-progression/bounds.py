"""Outer bounds on interval censoring from public risk rows and KM traces."""
from functools import lru_cache
from math import ceil, floor
from fractions import Fraction as F
from digit import trace
import numpy as np

RISK={
 "OS-A":([240,193,137,109,72,54,34,18,10],42),
 "OS-B":([242,204,165,138,101,70,41,27,17],53),
 "OS-C":([242,180,146,119,88,65,38,26,14],66),
 "IRC-A":([240,104,34,17,9,8,4,2,0],51),
 "IRC-B":([242,154,81,47,33,17,11,9,6],64),
 "IRC-C":([242,115,59,31,17,10,6,4,1],74),
 "INV-A":([240,109,41,17,13,11,7,3,1],17),
 "INV-B":([242,152,84,52,32,19,12,9,5],22),
 "INV-C":([242,117,64,37,22,15,7,5,1],46),
}

@lru_cache(None)
def traces(key):
 typ,arm=key.split("-")
 if arm=="C":
  return [trace(f"{typ}-{p}",False,v) for p in ("A","B") for v in (-1,0,1)]
 return [trace(key,True,v) for v in (-1,0,1)]

@lru_cache(None)
def landmark(key,t,wiggle=.07,vertical=.006):
 if t==0:return F(1),F(1)
 v=[float(o) for a in traces(key) for o in np.interp([t-wiggle,t+wiggle],*a)]
 # Integer outward rounding, then exact rational arithmetic.
 return F(max(0,floor((min(v)-vertical)*10000)),10000),F(min(10000,ceil((max(v)+vertical)*10000)),10000)

def censor(key,wiggle,vertical):
 r,ct=RISK[key]
 k=len(r); N=r[0]; q=[landmark(key,3*i,wiggle,vertical) for i in range(k)]
 INF=10**5
 M=[[0 if i==j else INF for j in range(k)] for i in range(k)]
 constraints=[]
 for i in range(k):
  for j in range(i+1,k):
   a,b=q[i];c,d=q[j]
   L=(c/b if b else 0);U=min(1,d/a if a else 1)
   lo=max(0,ceil(r[i]*L-r[j]))
   hi=min(r[i]-r[j],floor(r[i]-r[j]/U) if U else r[i]-r[j])
   if i==0:
    lo=max(lo,ct-r[j]);hi=min(hi,ct)
   M[i][j]=hi;M[j][i]=-lo
   constraints.append((i,j,lo,hi))
 for i in range(k):
  for a in range(k):
   for b in range(k):M[a][b]=min(M[a][b],M[a][i]+M[i][b])
 assert all(M[i][i]==0 for i in range(k)),(key,wiggle,vertical,M)
 low=[-M[j][0] for j in range(k)]
 high=M[0]
 # Verify that both shortest-path extremal vectors realize all
 # difference inequalities, but the inequalities are only necessary for raw KM.
 assert all(l<=xs[j]-xs[i]<=u for xs in (low,high) for i,j,l,u in constraints)
 return low,high

def show_bounds(variant):
 wiggle,vertical=variant
 print(f"\nLandmark sensitivity: ±{wiggle:.2f} mo and ±{vertical:.3f} survival")
 D={k:censor(k,wiggle,vertical) for k in RISK}
 for family in ("OS","IRC","INV"):
  for j in (1,2,3,4,6):
   C=family+"-C";nc=RISK[C][0][0];c=RISK[C][0][j];lc,hc=[x[j] for x in D[C]]
   for a in ("A","B"):
    K=family+"-"+a; nt=RISK[K][0][0];r=RISK[K][0][j];lt,ht=[x[j] for x in D[K]]
    low,hi=(F(r,nt)-F(c+hc,nc),F(r+ht,nt)-F(c,nc))
    q0=F(r,nt)-F(c,nc);q1=F(r+lt,nt)-F(c+hc,nc)
    print(f"{family} {3*j:2} {a}-C: censored {lt:2}..{ht:<2} vs {lc:2}..{hc:<2}; "
          f"gap [{100*float(low):+6.2f},{100*float(hi):+6.2f}] pp; "
          f"minimum with equal censored success fraction {100*float(min(q0,q1)):+6.2f} pp")
if __name__=="__main__":
 for v in ((.07,.006),(.13,.012)):
  show_bounds(v)
