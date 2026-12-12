from collections import defaultdict
V=defaultdict(list)
for l in open('coords'):
 z=l.split();kind=z[0]
 if kind=='vec':
  n=int(z[1]);q=list(map(int,z[2:]));V[n].append(tuple(zip(q[::2],q[1::2])))
 if kind=='marked':
  q=list(map(int,z[1:]));u=tuple(zip(q[::2],q[1::2]))
print('u',u)
raw=list(map(int,open('input5').read().splitlines()[7].split()));assert len(raw)==30
def conj(a):x,y=a;return x+y,-y
def mul(a,b):
 x,y=a;z,w=b;return x*z-5*y*w,x*w+y*z+y*w
def add(a,b):return a[0]+b[0],a[1]+b[1]
def suma(a):
 z=(0,0)
 for x in a:z=add(z,x)
 return z
def mv(A,v):return tuple(suma(mul(x,y)for x,y in zip(row,v))for row in A)
def tr(A):return tuple(zip(*A))
H=[[(0,0)]*5 for _ in range(5)]; q=iter(zip(raw[::2],raw[1::2]))
for i in range(5):
 for j in range(i+1):
  H[i][j]=next(q);H[j][i]=conj(H[i][j])
def inn(x,y):return suma(mul(conj(a),b)for a,b in zip(x,y))
W={n:[(v,mv(H,v))for v in V[n]]for n in [3,4]}
res=[];fix=[]
def go(U):
  j=len(U)
  if j==5:
   A=tr(U);res.append(A)
   if mv(A,u)==u:fix.append(A)
   return
  for v,w in W[H[j][j][0]]:
   if all(inn(p,w)==H[i][j] for i,p in enumerate(U)):go(U+[v])
go([])
assert len(res)==20
def I():return tuple(tuple((int(i==j),0) for j in range(5))for i in range(5))
print('fix',len(fix))
for A in fix:
 B=tr([mv(A,v)for v in tr(A)])
 print('trace',suma(A[i][i]for i in range(5)),'order2',B==I(),A)
def mmul(A,B):return tr([mv(A,v)for v in tr(B)])
v=fix[0]
r=I()
for _ in range(5):r=mmul(r,v)
assert r==I() and v!=I()
assert mmul(tr(tuple(tuple(conj(z)for z in a)for a in v)),mmul(H,v))==tuple(map(tuple,H))
print('order five witness exact')

