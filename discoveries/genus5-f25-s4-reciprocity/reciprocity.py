from localdegree import *
def Pts():
 Q=[]
 for l in reps():
  x,y,z=l
  if not sm(prod(v,*([x]*i+[y]*j+[z]*k))for v,i,j,k in mons):
   Q.append(l)
 return Q
ps=Pts()
assert len(ps)==44,len(ps)
def linear(l,p,A=add,M=mul):
 a=0
 for x,y in zip(l,p):a=A[a][M[x][y]]
 return a
def quad(x):
 a,b,c=x
 return tuple([1,mul[b][iv[a]],mul[c][iv[a]]]if a else [0,1,mul[c][iv[b]]]if b else [0,0,1])
def p2coord(x):
 a=next(y for y in x if y)
 return tuple(M[I[a]][y]for y in x)
def pri(P):
 return quad(P)
idx={p:i for i,p in enumerate(ps)}
# Compute full rational line sections with multiplicity from binary quartic.
sections=[]
for l in reps():
 i=next(i for i,x in enumerate(l) if x)
 a,b=[j for j in range(3)if j!=i]
 v=[0,0,0];w=v.copy();v[a]=w[b]=1;v[i]=neg[l[a]];w[i]=neg[l[b]]
 Q=rst(v,w)
 pol=Q[:]
 while not pol[-1]:pol.pop()
 nn=5-len(pol);masks=(1<<idx[quad(w)] if nn%2 else 0)
 for t in F:
  e=0
  while len(pol)>1 and evalv(pol,t)==0:
   pol=fac(pol,t);e+=1
  if e%2:
   u=tuple(add[v[j]][mul[t][w[j]]]for j in range(3))
   masks^=1<<idx[quad(u)]
 if len(pol)==1:sections.append((l,masks))
print('split sections',len(sections))
assert len(sections)==137
# Independently reconstruct all line intersection multiplicities from the
# four polynomial derivatives in the binary restriction at each rational
# projective parameter. The sum of rational multiplicities must be four.
def independent_sections():
 from math import comb
 for l in reps():
  i=next(i for i,u in enumerate(l) if u)
  a,b=[j for j in range(3) if j!=i]
  u=[0]*3;v=[0]*3;u[a]=v[b]=1;u[i]=neg[l[a]];v[i]=neg[l[b]]
  P=rst(u,v);total=mask=0
  for z in F:
   r=next(j for j in range(5) if sm(prod(P[k],comb(k,j)%5,powr(z,k-j)) for k in range(j,5)))
   total+=r
   if r%2:mask^=1<<idx[quad(tuple(add[h][mul[z][q]] for h,q in zip(u,v)))]
  r=next(j for j in range(5) if P[4-j]);total+=r
  if r%2:mask^=1<<idx[quad(v)]
  if total==4:yield l,mask
assert sections==list(independent_sections())
def refE(P,d):return (L1 if d==1 else L2)(P,ref)
cache={}
def constraints(DD):
 inert=[i for i in range(len(ps))if not any(d==1 and idx[quad(P)]==i for d,P in DD)]
 n=(4-sum(d==1 for d,P in DD))//2
 choices=[sum(1<<i for i in c)for c in combinations(inert,n)]
 for l,m in sections:
  ch=0
  for d,P in DD:
   u=linear(l,P,add,mul) if d==1 else linear(l,P,A,M)
   if not u:break
   refv=cache.get((d,P))
   if refv is None:cache[d,P]=refv=refE(P,d)
   v=(pw(pr(u,refv),12) if d==1 else p2(m2(u,refv),312))
   assert v in [1,4];ch^=(v==4)
  else: choices=[a for a in choices if (a&m).bit_count()%2==ch]
  if not choices:break
 return choices
res=[(p[:4],q[:4],len(choices))for p,q in sur if (choices:=constraints(p[4]+q[4]))]
print('reciprocity survivors',len(res),res)
assert not res
# Re-run without the bitangent parity prefilter.
all_pairs=[(p,q) for p,q in combinations(box,2) if p[0]!=q[0]]
assert not any(constraints(p[4]+q[4]) for p,q in all_pairs)
print('all rational-place pairs independently tested',len(all_pairs))
