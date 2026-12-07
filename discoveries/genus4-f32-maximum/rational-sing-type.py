from sections32 import *
def dot(a,b):return xor(M[x][y] for x,y in zip(a,b))
invR=[]
r1,r2,r3=1,2,3
for d in ((1,0,0),(0,1,0),(0,0,1)):
 for a,b,c in product(range(32),repeat=3):
  if tuple(a^M[b][r]^M[c][sq(r)] for r in (1,2,3))==d:
   invR.append((a,b,c));break
lines=[list(map(int,l.split())) for l in Path("allsing32.txt").read_text().splitlines()]
sing=sorted({i for n,*r in lines for i in r[5:]})
jetlines=[list(map(int,l.split())) for l in Path("jet32.txt").read_text().splitlines()]
cache={}
for i in sing:
 p,q=coords[i]
 d3=F(p)==neg(V(q));d3p=F(p)==V(q)
 lo=d3+d3p-4*int(p is None)-2*int(q is None)-2*int(q==T)
 X,Y=jets(p)[0],jets(q)[0]
 ans=[]
 for j,r in enumerate((1,2,3)):
  Yc={k:M[t][powm(r,k)] for k,t in Y.items()}
  L=ps(ps(pm(X,X),Yc),pi(Yc))
  assert min(L)==lo
  scale=M[iv[L[lo]]][powm(r,int(q is None)+d3)]
  ans.append([M[scale][v] for v in jetlines[i][j*15+10:j*15+15]])
 cache[i]=ans
summ=Counter(); nonordinary=[]
for n,*r in lines:
 coef=r[:5];types=[]
 for i in r[5:]:
  a,b,c=(dot([row[j] for row in invR],[dot(v,coef) for v in cache[i]]) for j in range(3))
  roots=sum(a^M[b][s]^M[c][sq(s)]==0 for s in range(32))+int(not c)
  types.append((b!=0,roots))
  if not b: nonordinary.append((n,coef,i,(a,b,c),roots))
 summ[n,tuple(sorted(types))]+=1
for k,v in sorted(summ.items()):print(k,v)
print('nonordinary',len(nonordinary))
for a in nonordinary[:15]:print(a)
def subst_poly(s,r,b):
 T={1:r}
 if b:T[2]=b
 out={}; pows={0:one,1:T,-1:pi(T)}
 for k in range(2,MAX+1):pows[k]=pm(pows[k-1],T)
 for k in range(-2,-8,-1):pows[k]=pm(pows[k+1],pows[-1])
 for k,z in s.items():
  out=ps(out,{i:M[z][a] for i,a in pows[k].items()})
 return out
D=Counter();samples={}
for n,c,i,(a,b,d),_ in nonordinary:
 p,q=coords[i]
 if not (a and d):
  print('EXCEPTION zero slope', n,c,i,(a,b,d));continue
 r=next(r for r in range(1,32) if a^M[d][sq(r)]==0)
 k=int(F(p)==V(q))-5*int(p is None)-3*int(q is None)-2*int(q==T)
 co=[dot(c,[v[i] for v in B]) for i in range(25)]
 X,Y=J[p][0],J[q][1]
 def get(b,e):
  Yc=[subst_poly(y,r,b) for y in Y]
  return xor(M[z][pm(x,y).get(k+e,0)] for z,(x,y) in zip(co,product(X,Yc)))
 assert not any(get(0,i) for i in range(3))
 cubic=get(0,3)
 if cubic:
  D[n,'cusp delta1']+=1
  continue
 assert get(1,3)==0
 v0=get(0,4); v1=get(1,4); v2=get(2,4)
 yy=M[v2^v0^M[2][v1^v0]][iv[sq(2)^2]]
 xx=v1^v0^yy;zz=v0
 assert yy and get(3,4)==M[yy][sq(3)]^M[xx][3]^zz
 roots=[s for s in range(32) if M[yy][sq(s)]^M[xx][s]^zz==0]
 D[n,'quartic',bool(xx),len(roots)]+=1
 samples[n,bool(xx),len(roots)]=(c,p,q,r,(yy,xx,zz),roots)
print('higher',D)
print('quartic examples',samples)
