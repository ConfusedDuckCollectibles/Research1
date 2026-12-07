"""Recount Howe's public 71-point witness; shifted y does not enter it."""
from sections32 import P,M,iv,sq
p=[1]
for i in range(31):p.append(M[p[-1]][2])
solutions=[sum(sq(z)^z==a for z in range(32)) for a in range(32)]
count=1 # ramification at infinity
poles=0
for R in P[1:]:
 x,y=R
 numer=M[p[14]][sq(x)]^M[p[24]][x]^p[18]
 if x==2:
  assert numer
  count+=1;poles+=1
 else:count+=solutions[M[numer][iv[x^2]]]
assert poles==2 and p[14]!=p[7] and count==71
print("Howe witness: three simple reduced poles, genus 4, 71 rational points")
