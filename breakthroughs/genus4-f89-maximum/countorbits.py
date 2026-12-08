"""Burnside verification of section-orbit counts, independently of canonical chart code."""
import sys
from data89 import p
def rank(a):
 a=[[x%p for x in row] for row in a]
 k=0
 for j in range(len(a[0])):
  i=next((i for i in range(k,len(a)) if a[i][j]),None)
  if i is None:continue
  a[k],a[i]=a[i],a[k]
  c=pow(a[k][j],-1,p);a[k]=[c*x%p for x in a[k]]
  for i in range(k+1,len(a)):a[i]=[(x-a[i][j]*y)%p for x,y in zip(a[i],a[k])]
  k+=1
  if k==len(a):break
 return k
def fixed(g):
 out=0
 for t in range(1,p):
  k=len(g)-rank([[x-t*int(i==j) for j,x in enumerate(r)] for i,r in enumerate(g)])
  out+=(p**k-1)//(p-1)
 return out
if __name__=='__main__':
 for f in sys.argv[1:]:
  with open(f) as s:
   n=int(s.readline())
   fix=[fixed([list(map(int,s.readline().split())) for j in range(6)]) for i in range(n)]
   assert sum(fix)%n==0
   print(f,len(fix),fix,sum(fix)//n)
