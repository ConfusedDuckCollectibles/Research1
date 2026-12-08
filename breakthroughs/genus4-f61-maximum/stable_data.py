from itertools import product
p=61
m=lambda a:a%p
def m2(x,y):return (m(x[0]*y[0]+2*x[1]*y[1]),m(x[0]*y[1]+x[1]*y[0]))
def a2(x,y):return (m(x[0]+y[0]),m(x[1]+y[1]))
def n2(x):return m(-x[0]),m(-x[1])
def c2(x):return x[0],m(-x[1])
def p2(x,n):
 r=(1,0)
 while n:
  if n&1:r=m2(r,x)
  x=m2(x,x);n//=2
 return r
els=list(product(range(p),repeat=2))
roots={}
for x in els:roots.setdefault(m2(x,x),[]).append(x)
def sh(x,y,b):
 inv=p2(x,p*p-2)
 return m2((b,0),inv),n2(m2((b,0),m2(y,m2(inv,inv))))
def row(x,y):
 xx=m2(x,x)
 return [xx,m2(xx,x),m2(x,y),(1,0),x,y]
def matrices(a,b):
 # y^2=x(x^2+a*x+b) for the curve E' on the source of the dual 2-isogeny.
 fs=[];seen=set(); cnt=[0,0]
 for x in els:
  if x==(0,0):continue
  q=m2(x,a2(m2(x,a2(x,(a,0))),(b,0)))
  for y in roots.get(q,[]):
   P=x,y
   if P in seen:continue
   Q=sh(x,y,b)
   if P==Q:raise Exception()
   rat=x[1]==y[1]==0
   if not rat and tuple(c2(v) for v in P)!=Q: continue
   seen|={P,Q};cnt[not rat]+=1
   f=row(*P);g=row(*Q)
   # form: f_first X^3 + f_last X^2 Y - g_last XY^2 - g_first Y^3
   cov=[]
   for j in range(6):
    t=[(0,0)]*4
    if j<3:t[0],t[3]=f[j],n2(g[j])
    else:t[1],t[2]=f[j],n2(g[j])
    if rat:assert all(v[1]==0 for v in t); u=[v[0] for v in t]
    else:
     # Substitute X=S+sqrt(2) T, Y=S-sqrt(2) T, divide form by sqrt(2).
     # Coefficients stored descending in S, i.e. cubic in S/T.
     l=[(1,0),(0,1)];r=[(1,0),(0,60)]; u2=[(0,0)]*4
     for i,v in enumerate(t):
      z=[v]
      for j1 in range(3):
       w=l if j1<3-i else r
       zz=[(0,0)]*(len(z)+1)
       for j2,c in enumerate(z):
        zz[j2]=a2(zz[j2],m2(c,w[0])); zz[j2+1]=a2(zz[j2+1],m2(c,w[1]))
       z=zz
      u2=[a2(c,d) for c,d in zip(u2,z)]
     assert all(v[0]==0 for v in u2);u=[v[1] for v in u2]
    cov.append(u)
   fs.append(cov)
 # The rational fiber at O, modeled in local generators t^-3 and 1.
 fs.append([[0,0,0,0],[1,0,0,0],[0,0,0,m(-b*b)],[0,0,60,0],[0,0,0,0],[0,60,0,0]])
 assert len(fs)==74,(a,b,len(fs),cnt)
 return fs
bases=[(2,0,0),(3,24,52),(6,8,55)]
for k,(A,B,t) in enumerate(bases):
 a=m(3*t);b=m(3*t*t+A)
 ap,bp=m(-2*a),m(a*a-4*b)
 f=matrices(ap,bp)
 with open(f'stable{k}.txt','w') as s:
  for m0 in f:s.write(' '.join(str(v) for w in m0 for v in w)+'\n')
 print(k,'target',(a,b),'source',(ap,bp),len(f))
