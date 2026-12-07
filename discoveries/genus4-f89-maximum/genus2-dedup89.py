"""Exact PGL2 and scalar-square check on roots over F89^2."""
from itertools import product,permutations
from pathlib import Path
import json
p=89
assert pow(3,44,p)==88
def a(u,v):return ((u%p+v%p)%p)+p*((u//p+v//p)%p)
def neg(u):return (-u%p)+p*((-(u//p))%p)
def s(u,v):return a(u,neg(v))
def m(u,v):
 x,y=u%p,u//p;z,w=v%p,v//p
 return (x*z+3*y*w)%p+p*((x*w+y*z)%p)
def inv(u):
 x,y=u%p,u//p;k=pow((x*x-3*y*y)%p,-1,p)
 return (x*k)%p+p*((-y*k)%p)
def ev(F,v):
 w=0
 for c in F[::-1]:w=a(m(w,v),c)
 return w
def mat(u,v):return tuple(a(m(u[2*i],v[j]),m(u[2*i+1],v[2+j])) for i in range(2) for j in range(2))
def norm(a0,b,c):
 d=s(c,a0);e=s(c,b)
 return (d,neg(m(d,b)),e,neg(m(e,a0)))
def same(F,Fs,G,Gs):
 M=norm(*Fs[:3])
 for b in permutations(Gs,3):
  N=norm(*b);V=mat((N[3],neg(N[1]),neg(N[2]),N[0]),M)
  D=inv(next(v for v in V if v))
  A=tuple(m(v,D) for v in V)
  if any(v>=p for v in A):continue
  # Check all geometric roots; denominator zeros correspond to infinity, not a target root.
  pi=lambda x:(a(m(A[0],x),A[1]),a(m(A[2],x),A[3]))
  P=[pi(x) for x in Fs]
  if any(not v for u,v in P) or {m(u,inv(v)) for u,v in P}!=set(Gs):continue
  for x in range(p):
   f=ev(F,x)
   u,v=pi(x)
   if f and v:
    h=ev(G,m(u,inv(v)));assert h
    if pow(h*pow(f,-1,p)%p,44,p)==1:return A
    break
 return None
front=[]
D=json.loads(Path('genus2-89-models.json').read_text())
for A,B,K,Z,F in D:
 roots=[x for x in range(p*p) if not ev(F,x)]
 assert len(roots)==6
 for i,(G,O,covered) in enumerate(front):
  T=same(F,roots,G,O)
  if T:
   covered.append([A,B,K,Z,T]);break
 else:
  # Normalize leading square coefficient to one, preserving roots.
  assert pow(F[-1],44,p)==1
  h=pow(F[-1],-1,p);F=[c*h%p for c in F]
  front.append([F,roots,[[A,B,K,Z,(1,0,0,1)]]])
for F,O,c in front:print('rep',F,'covers',c,flush=True)
Path('genus2-89-dedup.json').write_text(json.dumps(front)+'\n')
