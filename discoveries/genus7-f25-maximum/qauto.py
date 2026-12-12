import sys
from collections import defaultdict
from itertools import chain
ix=int(sys.argv[1]); V=defaultdict(list); marks=[]
for l in open(f'qc.{ix}'):
 z=l.split()
 if z[0] not in ('vec','marked'):continue
 q=list(map(int,z[2:] if z[0]=='vec' else z[1:]));v=tuple(zip(q[::2],q[1::2]))
 if z[0]=='vec':V[int(z[1])].append(v)
 else: marks.append(v)
N=7;raw=list(map(int,open('input7').read().splitlines()[2*ix-1].split()))
def conj(a):x,y=a;return x+y,-y
def mul(a,b):
 x,y=a;z,w=b;return x*z-5*y*w,x*w+y*z+y*w
def suma(a):
 x=y=0
 for z,w in a:x+=z;y+=w
 return x,y
def mv(A,v):return tuple(suma(mul(x,y)for x,y in zip(row,v))for row in A)
def tr(A):return tuple(zip(*A))
H=[[(0,0)]*N for _ in range(N)]; q=iter(zip(raw[::2],raw[1::2]))
for i in range(N):
 for j in range(i+1):
  H[i][j]=next(q);H[j][i]=conj(H[i][j])
def inn(x,y):return suma(mul(conj(a),b)for a,b in zip(x,y))
I=tuple(tuple((int(i==j),0) for j in range(N))for i in range(N))
W={n:[(v,mv(H,v))for v in V[n]]for n in set(H[j][j][0]for j in range(N))}
for u in marks:
 hu=mv(H,u)
 ws=[[p for p in W[H[i][i][0]] if inn(p[0],hu)==hu[i]] for i in range(N)]
 order=sorted(range(N),key=lambda i:len(ws[i])); cols=[None]*N
 hit=set(); examples={}; total=0
 def go(k):
  global total
  if k==N:
   a=tr(cols);assert mv(a,u)==u
   total+=1
   if a==I:return
   m=a
   for p in range(2,13):
    m=tr([mv(a,v)for v in tr(m)])
    if m==I:
     hit.add(p);examples[p]=a;break
   return
  j=order[k]
  for v,hv in ws[j]:
   if all(inn(cols[i],hv)==H[i][j] for i in order[:k]):
    cols[j]=v;go(k+1)
 go(0)

 choice=next(p for p in (3,5,2) if p in hit)
 a=examples[choice]
 def mm(a,b): return tr([mv(a,v) for v in tr(b)])
 c=I
 for i in range(choice):c=mm(c,a)
 assert c==I and a!=I and mv(a,u)==u
 ct=tr(tuple(tuple(conj(z) for z in row) for row in a))
 assert mm(ct,mm(H,a))==tuple(map(tuple,H))
 trace=suma(a[i][i] for i in range(N))
 assert trace==({2:3,3:1,5:2}[choice],0),(ix,u,trace)
 print('mark',ix,choice,trace[0],trace[1],u)
