from itertools import product
import sys
skip=int(sys.argv[1]) if len(sys.argv)>1 else 0
def add(A,B):return tuple((a+b)%4 for a,b in zip(A,B))
def scale(A,k):return tuple(a*k%4 for a in A)
def mul(A,B):return tuple(sum(A[2*i+k]*B[2*k+j] for k in range(2))%4 for i in range(2) for j in range(2))
I=(1,0,0,1); w=(0,3,1,3)
all4=list(product(range(4),repeat=4))
for j in all4:
 if mul(j,j)!=scale(I,-5) or mul(j,w)!=mul(add(scale(I,-1),scale(w,-1)),j):continue
 A=(I,w,mul(w,j),scale(mul(add(I,scale(w,2)),add(I,j)),3))
 f={}
 for c in all4:
  mat=(0,0,0,0)
  for a,k in zip(A,c):mat=add(mat,scale(a,k))
  f[mat]=c
 if len(f)==256:
  if skip:
   skip-=1
   continue
  print("w, j: ",w,j,"basis",A)
  print(*f[(1,0,0,0)],*f[(0,1,1,0)])
  break
else:raise ValueError
