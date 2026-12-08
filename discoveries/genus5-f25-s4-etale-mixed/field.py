from itertools import product
from math import comb
import sys
mod=int(sys.argv[1]) if len(sys.argv)>1 else 2
F=range(25)
add=[[((a+b)%5)+5*((a//5+b//5)%5) for b in F] for a in F]
# low digits must sum modulo 5 independent of high; (a+b)%5 handles this
mul=[[(a%5*(b%5)+mod*(a//5)*(b//5))%5+5*((a%5*(b//5)+a//5*(b%5))%5) for b in F] for a in F]
neg=[next(b for b in F if add[a][b]==0) for a in F]
iv=[0]+[mul[a].index(1) for a in range(1,25)]
sq={mul[a][a] for a in F}
ns=next(a for a in F if a not in sq)
rr={a:[b for b in F if mul[b][b]==a] for a in F}
chi=[0 if a==0 else 1 if a in sq else -1 for a in F]
def powr(x,n):
 a=1
 while n:
  if n&1:a=mul[a][x]
  x=mul[x][x];n//=2
 return a
cube={powr(x,3) for x in F if x}
gn=next(x for x in F if x and x not in cube)
tw=[1,gn,mul[gn][gn]]
K=range(625)
A=[[add[a%25][b%25]+25*add[a//25][b//25] for b in K]for a in K]
M=[[add[mul[a%25][b%25]][mul[ns][mul[a//25][b//25]]]
 +25*add[mul[a%25][b//25]][mul[a//25][b%25]] for b in K]for a in K]
I=[0]+[M[x].index(1) for x in range(1,625)]
N=[u.index(0) for u in A]
roots={x:[] for x in K}
for x in K:roots[M[x][x]].append(x)
root_count=[0]*625
for x in range(1,625):root_count[M[x][M[x][x]]]+=1
assert set(root_count)=={0,3}
cubeK={x for x in K if root_count[x]}
print('F625 cube classes size',len(cubeK))

