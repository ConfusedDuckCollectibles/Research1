'''Verify positive witnesses, independently of the floating-point search.'''
def conj(z):return z[0]+z[1],-z[1]
def mul(x,y):a,b=x;c,d=y;return (a*c-5*b*d,a*d+b*c+b*d)
def norm(z):return z[0]**2+z[0]*z[1]+5*z[1]**2
def pairs(lst):return list(zip(lst[::2],lst[1::2]))
def ip(v,u,G):
 terms=[mul(mul(conj(v[i]),G[i][j]),u[j])for i in range(7)for j in range(7)]
 return tuple(map(sum,zip(*terms)))
C={}
for line in open('classes.dat'):
 i,a,n1,n2,*s=map(int,line.split());A=iter(pairs(s));G=[[None]*7 for j in range(7)]
 for k in range(7):
  for j in range(k+1): G[k][j]=next(A);G[j][k]=conj(G[k][j])
 C[i]=a,G
R=[];counts={}
w=list(l.split()for l in open('witness.tsv')); assert sorted(int(l[0])for l in w)==list(range(1,5226))
for k,rule,*fields in w:
 i=int(k);a,G=C[i];w=list(map(int,fields));counts[rule]=counts.get(rule,0)+1
 if rule=='sym':assert a==w[0] and a%4==0
 elif rule=='minor':
  r,m,n,b,c,*t=w; assert len(t)==28
  U,V=pairs(t[:14]),pairs(t[14:])
  assert ip(U,U,G)==(m,0) and ip(V,V,G)==(n,0) and ip(U,V,G)==(b,c) and r==m*n-norm((b,c)) and 1<=r<=5
 elif rule=='remains':assert a==2;R.append(i)
 else:assert False,(i,rule)
assert sorted(R)==[532,533,1267,1305,1370,1378,1665,1705]
print('Coverage validated:',counts,'remaining:',R)
import ast,re
s=open('paircheck.out').read()
m=list(re.finditer(r'^(\d+) (\d+) (\(.*?\)) (\[.*?\]) (\[.*?\])$',s,re.M))
assert [int(x[1])for x in m]==R
for l in m:
 i,r=int(l[1]),int(l[2]);h,t,u=[ast.literal_eval(l[j])for j in (3,4,5)];a,d,b=h;G=C[i][1];v,w=pairs(t),pairs(u)
 assert ip(v,v,G)==(a,0)and ip(w,w,G)==(d,0)and ip(v,w,G)==b and a*d-norm(b)==r
 assert (r,a,d,b)==((7,3,4,(-1,1)) if i not in (1665,1705) else (6,5,5,(-1,2)))
print('Eight final Gram witnesses validated without vector search.')
