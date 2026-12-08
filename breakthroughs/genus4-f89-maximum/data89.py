"""All stable degree-three Tschirnhausen classes modulo translations and inversion."""
from itertools import product
from dataclasses import dataclass
p=89
D=3
z=(0,0)
one=(1,0)
def S(x):return (x%p,0)
def mul(x,y):return ((x[0]*y[0]+D*x[1]*y[1])%p,(x[0]*y[1]+x[1]*y[0])%p)
def add(x,y):return ((x[0]+y[0])%p,(x[1]+y[1])%p)
def neg(x):return (-x[0]%p,-x[1]%p)
def sub(x,y):return add(x,neg(y))
def conj(x):return (x[0],-x[1]%p)
def inv(x):
 a=pow((x[0]*x[0]-D*x[1]*x[1])%p,-1,p)
 return (a*x[0]%p,-a*x[1]%p)
def div(x,y):return mul(x,inv(y))
def power(x,n):
 if n<0:return power(inv(x),-n)
 a=one
 while n:
  if n&1:a=mul(a,x)
  x=mul(x,x);n//=2
 return a
def polmul(a,b):
 out=[z]*(len(a)+len(b)-1)
 for i,c in enumerate(a):
  for j,d in enumerate(b):out[i+j]=add(out[i+j],mul(c,d))
 return out
def descend(t):
    q=[z]*4
    for i,v in enumerate(t):
        s=[v]
        for j in range(3):s=polmul(s,[one,(0,1 if j<3-i else p-1)])
        q=[add(x,y) for x,y in zip(q,s)]
    assert all(k[0]==0 for k in q)
    return [k[1] for k in q]
def lin_kernel(a):
 a=[list(map(lambda x:x%p,r)) for r in a]
 piv=[];j=0
 for k in range(len(a[0])):
  i=next((i for i in range(j,len(a)) if a[i][k]),None)
  if i is None:continue
  a[i],a[j]=a[j],a[i]
  scale=pow(a[j][k],-1,p);a[j]=[x*scale%p for x in a[j]]
  for r in range(len(a)):
   if r!=j:a[r]=[(x-a[r][k]*y)%p for x,y in zip(a[r],a[j])]
  piv.append(k);j+=1
  if j==len(a):break
 dim=len(a[0])
 return [tuple((-a[piv.index(c)][s] if c in piv else int(s==c))%p for c in range(dim)) for s in range(dim) if s not in piv]
def contract(row,c):
 v=z
 for t,w in zip(row,c):v=add(v,mul(t,S(w)))
 return v
roots={}
for x in product(range(p),repeat=2):roots.setdefault(mul(x,x),[]).append(x)
def eq(x,a,b):return mul(x,add(mul(x,add(x,S(a))),S(b)))
O=None
Q=(z,z)
def swap(P,b):
 if P==O:return Q
 if P==Q:return O
 x,y=P
 u=inv(x)
 return mul(S(b),u),neg(mul(S(b),mul(y,mul(u,u))))
def group(A,B,a,b):
 if A==O:return B
 if B==O:return A
 x,y=[k[0] for k in A];u,v=[k[0] for k in B]
 if x==u and (y+v)%p==0:return O
 m=((3*x*x+2*a*x+b)*pow(2*y,-1,p) if A==B else (v-y)*pow(u-x,-1,p))%p
 h=(m*m-a-x-u)%p
 return S(h),S(m*(x-h)-y)
def ordinary_uv(P,R):
 x,y=R;xp,yp=P
 if x==xp:
  assert y==neg(yp)
  return div(add(add(mul(S(3),mul(x,x)),mul(S(2*A),x)),S(B)),mul(S(2),y))
 return div(add(y,yp),sub(x,xp))
def newbase(a,b,P):
    x,y=[i[0] for i in P];K=swap(P,b);q2=pow(b,-1,p);ix=pow(x,-1,p)
    k0=-y*ix%p;k1=-ix%p;k2=-y*q2*ix**2%p
    def row(R):
        x0,y0=R
        u=ordinary_uv(P,R)
        return [one,x0,mul(x0,x0),y0,u,mul(u,u)]
    def fro_aux(R):
        x0,y0=R
        dy=div(add(add(mul(S(3),mul(x0,x0)),mul(S(2*a),x0)),S(b)),mul(S(2),y0))
        u=ordinary_uv(P,R)
        du=div(sub(dy,u),sub(x0,P[0]))
        return [z,one,mul(S(2),x0),dy,du,mul(S(2),mul(u,du))]
    F=lin_kernel([[1,0,0,0,k0,k0*k0],[0,0,0,1,k1,2*k0*k1],[x[0] for x in row(K)]])
    assert len(F)==3
    specials={
      O:([z,z,one,z,z,z],[z,one,z]),
      Q:([z,S(q2),z,z,S(k2),S(k1*k1+2*k0*k2)],[one,z,S(k0)]),
      P:([z,z,z,z,z,S(4*y*y)],[z,z,S(2*y)]),
      K:(fro_aux(K),[row(K)[j] for j in (0,1,4)]),
    }
    def ev(R):
        ar,br=specials[R] if R in specials else (row(R),[row(R)[j] for j in (0,1,4)])
        return [contract(ar,c) for c in F]+br
    return ev,{O:2,P:1},F

def base0(a,b):
    def ev(R):
        if R==O:return [z,one,z,z,z,S(-1)]
        if R==Q:return [z,z,inv(S(b)),one,z,z]
        x,y=R
        return [mul(x,x),power(x,3),mul(x,y),one,x,y]
    return ev,{O:3},None

def matrices(a,b,which):
    global A,B
    A,B=a,b
    points=[(x,y) for x in product(range(p),repeat=2) for y in roots.get(eq(x,a,b),[])]
    rational=[R for R in points if all(v[1]==0 for v in R)]+[O]
    assert len(rational)==108
    triple={group(group(R,R,a,b),R,a,b) for R in rational}
    assert len(triple)==36
    if which:
        P=next(R for R in rational if R and R[1]!=z and R not in triple and swap(R,b)[0]!=R[0])
        ev,M,F=newbase(a,b,P)
    else:
        P=None;ev,M,F=base0(a,b)
    fs=[]; raw=[]; seen=set()
    for R in points+[O]:
        if R in seen:continue
        U=swap(R,b)
        rat=R is None or all(v[1]==0 for v in R)
        if not rat and tuple(conj(v) for v in R)!=U:continue
        seen.update([R,U])
        f=ev(R);g=ev(U)
        mr,mu=M.get(R,0),M.get(U,0)
        n2=2*mu-mr
        if mr or mu:
            assert rat
            # t_U(sigma R) = k t_R + ... for the chosen local parameters.
            if R==O:k=S(b)
            elif R==Q:k=inv(S(b))
            else:k=div(S(-b),mul(R[0],R[0]))
            g=[mul(x,power(k,-(n2 if i<3 else mu))) for i,x in enumerate(g)]
        gg=[];ff=[]
        for j in range(6):
            t=[z]*4
            if j<3:t[0],t[3]=f[j],neg(g[j])
            else:t[1],t[2]=f[j],neg(g[j])
            gg.append(t)
            ff.append([w[0] for w in t] if rat else descend(t))
        fs.append(ff);raw.append((rat,R,U,gg))
    assert len(fs)==108
    print('choices',a,b,which,'P',P,'basis',F, 'split',sum(r for r,*x in raw))
    return fs,raw
BASES=[(1,8),(3,34),(13,32)]
def source(ab):
     A0,B0=ab
     t=next(t for t in range(p) if (t**3+A0*t+B0)%p==0)
     a=3*t%p;b=(3*t*t+A0)%p
     ap=(-2*a)%p;bp=(a*a-4*b)%p
     return ap,bp
if __name__=='__main__':
 for i,ab in enumerate(BASES):
  for j in [0,1]:
   s,raw=matrices(*source(ab),j)
   with open(f'm{i}{j}.txt','w') as f:
    for m in s:print(*(x for row in m for x in row),file=f)
