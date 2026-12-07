import sys
import re
import sympy as S
x=S.symbols('w')
recs=re.split(r'&Hlattice \(#(\d+) <- #[^)]+\)\n',open(sys.argv[1]).read().split('&Gram')[0])
D=[]
for i,t in zip(recs[1::2],recs[2::2]):
 rows=[z.split() for z in t.strip().splitlines()[:4]]
 H=S.zeros(4)
 for a,row in enumerate(rows):
  assert len(row)==a+1
  for b,v in enumerate(row):
   H[a,b]=S.sympify(re.sub(r'(\d)w',r'\1*w',v))
   if a!=b:H[b,a]=H[a,b].subs(x,1-x)
 D.append((int(i),H,t))
from fractions import Fraction as Q
from math import floor,isqrt
import numpy as np
I=np.eye(8,dtype=np.int64)
Ix=np.eye(4,dtype=np.int64)
W=np.block([[0*Ix,-11*Ix],[Ix,Ix]])
def vectors(G,ks):
 M=[[Q(int(z)) for z in row] for row in G]
 n=len(M);U=[[Q(0)]*n for i in range(n)];d=[None]*n
 for i in range(n):
  d[i]=M[i][i]-sum(d[k]*U[k][i]**2 for k in range(i))
  for j in range(i+1,n):
   U[i][j]=(M[i][j]-sum(d[k]*U[k][i]*U[k][j] for k in range(i)))/d[i]
 z=[0]*n; out={k:[] for k in ks}; cap=max(ks)
 def rec(i,left):
  if i<0:
   if cap-left in out:out[cap-left].append(z[:])
   return
  c=-sum(U[i][j]*z[j] for j in range(i+1,n));r=left/d[i]
  # Integers satisfying exact squared inequality; bound infers the radius
  k=isqrt(r.numerator//r.denominator)+2;m=floor(c)
  for a in range(m-k,m+k+1):
   t=left-d[i]*(a-c)**2
   if t>=0:z[i]=a;rec(i-1,t)
 rec(n-1,Q(cap));return {k:np.array(v,dtype=np.int64) for k,v in out.items()}
def group(G):
 diag=G.diagonal()[:4].tolist()
 vecs=vectors(G,set(diag)|{2})
 if len(vecs[2]):return None
 GS=G@W
 ts=[[None]*4 for j in range(4)]
 for i in range(4):
  for j in range(i+1,4):
   vi,vj=vecs[diag[i]],vecs[diag[j]]
   ts[i][j]=(vi@G@vj.T==G[i,j]) & (vi@GS@vj.T==GS[i,j])
 def rec(v,j):
  if j==4:
   A=np.array([vecs[diag[k]][v[k]] for k in range(4)]).T
   yield np.column_stack((A,W@A));return
  good=np.ones(len(vecs[diag[j]]),dtype=bool)
  for k,i in enumerate(v):good &= ts[k][j][i]
  for i in np.nonzero(good)[0]:yield from rec(v+[i],j+1)
 return list(rec([],0))
for i,H,t in D:
 a=np.array(H.subs(x,0)).astype(int)
 b=np.array(H.diff(x)).astype(int)
 # h(z,z') conjugate-linear in first input.
 G0=2*a+b;G1=a-21*b
 G=np.block([[G0,G1],[G1.T,11*G0]])
 assert np.array_equal(G,G.T)
 line=t.strip().splitlines()[4].split("=")[1].strip()
 size=1
 for z in line.split('*'):
  u,_,v=z.partition('^')
  size*=int(u)**int(v or 1)
 if size!=4 or re.search(r'#short vectors:\s*([1-9]\d*)',t):continue
 A=group(G)
 assert A is not None and len(A)==4,(i,size)
 rest=[M for M in A if not (np.array_equal(M,I) or np.array_equal(M,-I))]
 assert len(rest)==2 and all(np.array_equal(M@M,I) for M in rest)
 rank=sorted(int(np.trace(M)//2) for M in rest)
 # Strong Torelli lifts one sign. Trace zero forces genus two for both signs.
 print(i, rank)
