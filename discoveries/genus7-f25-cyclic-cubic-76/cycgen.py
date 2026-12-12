from itertools import product
from collections import Counter
import sys,os
alt=os.environ.get('CYC_ALT')=='1'
order=range(24,0,-1) if alt else range(1,25)
A=[[((x+y)%5)+5*((x//5+y//5)%5) for y in range(25)]for x in range(25)]
M=[[(((x%5)*(y%5)+2*(x//5)*(y//5))%5)+5*((x%5*(y//5)+x//5*(y%5))%5) for y in range(25)]for x in range(25)]
def Fadd(a,b):return A[a][b]
def Fmul(a,b):return M[a][b]
def Fneg(a):return M[4][a]
def pw(z,n,mul,one=1):
 r=one
 while n:
  if n&1:r=mul(r,z)
  z=mul(z,z);n//=2
 return r
inv=[None]+[pw(a,23,Fmul) for a in range(1,25)]
eta=next(a for a in order if pw(a,12,Fmul)==4)
cube=next(a for a in range(1,25)if pw(a,8,Fmul)!=1)
omega=next(a for a in order if a!=1 and pw(a,3,Fmul)==1)
ch=[None]+[[1,omega,M[omega][omega]].index(pw(a,8,Fmul)) for a in range(1,25)]
def ec(k,mul,add,r):
 sq=[[] for _ in range(r)]
 for y in range(r):sq[mul(y,y)].append(y)
 return [(x,y)for x in range(r) for y in sq[add(mul(x,mul(x,x)),k)]]
C=next(k for k in order if len(ec(k,Fmul,Fadd,25))==35)
PP=[None]+ec(C,Fmul,Fadd,25);ID={v:i for i,v in enumerate(PP)}; assert len(PP)==36
def neg(p):return None if p is None else (p[0],Fneg(p[1]))
def slope(p,q):
 x,y=p;u,v=q
 if x==u:
  if v!=y or y==0:return None
  den=M[2][y];num=M[3][M[x][x]]
 else:
  den=A[u][Fneg(x)];num=A[v][Fneg(y)]
 return M[num][inv[den]]
def join(p,q):
 if p is None:return q
 if q is None:return p
 x,y=p;u,v=q
 m=slope(p,q)
 if m is None:return None
 z=A[M[m][m]][Fneg(A[x][u])]
 w=A[M[m][A[x][Fneg(z)]]][Fneg(y)]
 return z,w
J=[[ID[join(p,q)] for q in PP]for p in PP]
assert all(J[J[p][p]][p]==J[J[p][p]][p] and J[J[J[J[J[p][p]][p]][p]][p]][p]==0 for p in range(36))
def Fs(a,j):
 if j==0:return A[M[a][M[a][a]]][C]
 if j==1:return M[3][M[a][a]]
 if j==2:return M[3][a]
 if j==3:return 1
 return 0
Y={}
for p in PP[1:]:
 x,y=p
 if not y:continue
 Y[p]=[y]
 for d in range(1,5):
  r=Fs(x,d)
  for k in range(1,d):r=A[r][Fneg(M[Y[p][k]][Y[p][d-k]])]
  Y[p].append(M[r][inv[M[2][y]]])
def pol(v,x):
 r=0
 for a in reversed(v):r=A[M[r][x]][a]
 return r
def line_chars(v):
 v=list(v)
 while v and not v[-1]:v.pop()
 out=[]
 for p in PP:
  if p is None:
   out.append(ch[Fneg(v[-1])] if len(v)==3 else 0)
   continue
  x,y=p
  z=A[y][Fneg(pol(v,x))]
  if z:out.append(ch[z]);continue
  if not y:out.append(0);continue
  vv=v+[0]*(3-len(v))
  q=[M[2][M[vv[2]][x]], vv[2],0,0]
  q[0]=A[q[0]][vv[1]]
  z=next(A[Y[p][j]][Fneg(q[j-1])] for j in range(1,5) if A[Y[p][j]][Fneg(q[j-1])])
  out.append(ch[z])
 return out
def vert_chars(a):
 out=[]
 for p in PP:
  if p is None:out.append(0);continue
  x,y=p
  if x!=a:out.append(ch[A[x][Fneg(a)]])
  else:out.append(0 if y else ch[inv[Fs(x,1)]])
 return out
def subV(x,y):return [(a-b)%3 for a,b in zip(x,y)]
def joinV(p,q):
 if p is None or q is None:return [0]*36
 m=slope(p,q)
 if m is None:return vert_chars(p[0])
 out=line_chars((A[p[1]][Fneg(M[m][p[0]])],m))
 r=join(p,q)
 return subV(out,vert_chars(r[0]))
L=[[joinV(p,q) for q in PP] for p in PP]
def pack(z):
 return tuple(sum((c==j)<<i for i,c in enumerate(z)) for j in (1,2))
def packout(z):return ' '.join(map(str,pack(z)))
def field(d,k0):
 size=25**d
 guts=[tuple(x//25**i%25 for i in range(d))for x in range(size)]
 def ad(x,y):return sum(A[a][b]*25**i for i,(a,b)in enumerate(zip(guts[x],guts[y])))
 def neg(x):return sum(Fneg(a)*25**i for i,a in enumerate(guts[x]))
 def mu(x,y):
  v=[0]*(2*d-1)
  for i,a in enumerate(guts[x]):
   if a:
    for j,b in enumerate(guts[y]):
     if b:v[i+j]=A[v[i+j]][M[a][b]]
  for j in range(d,len(v)):v[j-d]=A[v[j-d]][M[v[j]][k0]]
  return sum(v[i]*25**i for i in range(d))
 return size,ad,neg,mu
def places(d,k0):
 size,ad,neg,mu=field(d,k0)
 f=[pw(x,25,mu) for x in range(size)]
 assert all(f[f[x]]==x if d==2 else f[f[f[x]]]==x for x in range(size))
 pts=ec(C,mu,ad,size);seen=set();out=[]
 for p in pts:
  if p in seen:continue
  orb=[p];pnew=(f[p[0]],f[p[1]])
  while pnew!=p:
   orb.append(pnew);pnew=(f[pnew[0]],f[pnew[1]])
  seen.update(orb)
  if len(orb)==1:continue
  assert len(orb)==d
  xs=[x for x,y in orb]
  if len(set(xs))!=d:
   assert d==2 and xs[0]<25
   out.append((0,vert_chars(xs[0]),orb));continue
  # Lagrange interpolation of line/parabola through the orbit.
  v=[0]*d
  for x,y in orb:
   pol=[1];den=1
   for u,_ in orb:
    if x==u:continue
    den=mu(den,ad(x,neg(u)))
    tmp=[0]*(len(pol)+1)
    for j,z in enumerate(pol):
     tmp[j]=ad(tmp[j],mu(z,neg(u)));tmp[j+1]=ad(tmp[j+1],z)
    pol=tmp
   a=mu(y,pw(den,size-2,mu))
   for j,z in enumerate(pol):v[j]=ad(v[j],mu(a,z))
  assert max(v)<25
  vv=v+[0]*(3-d)
  if len(v)==3 and v[2]:
   p1=0
   for x in xs:p1=ad(p1,x)
   xx=ad(neg(mu(mu(2,mu(v[1],v[2])),pw(mu(v[2],v[2]),size-2,mu))),mu(pw(mu(v[2],v[2]),size-2,mu),1))
   xx=ad(xx,neg(p1))
   assert xx<25
   S=(xx,Fneg(A[v[0]][M[xx][A[v[1]][M[xx][v[2]]]]]))
  elif d==2:
   p1=ad(xs[0],xs[1]);xx=ad(M[v[1]][v[1]],neg(p1));assert xx<25
   S=(xx,Fneg(A[v[0]][M[xx][v[1]]]))
  else:S=None
  h=line_chars(v)
  if S is not None:h=subV(h,vert_chars(S[0]))
  out.append((ID[S],h,orb))
 assert len(seen)==len(pts)
 return out
P2=places(2,eta)
P3=places(3,cube)
assert len(P2)==270 and len(P3)==5280,(len(P2),len(P3))
print('curve',C,'eta',eta,'cube',cube,'omega',omega,'places',len(P2),len(P3),file=sys.stderr)
if __name__=='__main__':
 print(C,eta,cube,omega)
 for z in PP:print(*(z if z is not None else (-1,-1)))
 for p in range(36):
  for q in range(36):print(J[p][q],packout(L[p][q]))
 for arr in (P2,P3):
  print(len(arr))
  for k,z,pts in arr:print(k,packout(z),*(c for p in pts for c in p))
 