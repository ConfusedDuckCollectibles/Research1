from field import *
from itertools import combinations, product
from collections import Counter
from targets import rows
target={}
for r in rows((0,2,2,0)):target.setdefault(r[-2],set()).add(r[-1])
print('targets',sorted((k,sorted(v)) for k,v in target.items()),flush=True)
def alpha(t,a,Ar,Mm):
 return Ar[Mm[t][Ar[Mm[t][t]][a[0]]]][a[1]]
def points(eq,V,Ar,Mm,R):
 return [(x,y) for x in V for y in R[alpha(x,eq,Ar,Mm)]]+[(None,None)]
def earth(eq):
 aa,bb=eq
 for t in F:
  if alpha(t,eq,add,mul)==0 and add[mul[3][mul[t][t]]][aa]==0:return False
 return True
def curves():
 for eq in product(F,repeat=2):
  if not earth(eq):continue
  if any((mul[eq[0]][powr(u,4)],mul[eq[1]][powr(u,6)])<eq for u in range(1,25)):continue
  p=points(eq,F,add,mul,rr)
  if len(p)==32:yield eq,p
def ell(eq,Ar,Mm,Ii,Nn):
 a,b=eq
 def sub(x,y):return Ar[x][Nn[y]]
 def pr(*v):
  r=1
  for x in v:r=Mm[r][x]
  return r
 def qu(x,y):return pr(x,Ii[y])
 def der(x):return Ar[pr(3,x,x)][a]
 def line(P,Q):
  x,y=P; u,v=Q
  if x is None or u is None:
   return ('v',u if x is None else x)
  if x==u and y==Nn[v]:return ('v',x)
  s=qu(sub(v,y),sub(u,x)) if x!=u else qu(der(x),pr(2,y))
  return ('l',s,sub(y,pr(s,x)))
 def addition(P,Q):
  if P[0] is None:return Q
  if Q[0] is None:return P
  l=line(P,Q)
  if l[0]=='v':return None,None
  _,m,d=l; r=sub(sub(pr(m,m),P[0]),Q[0])
  return r,Nn[Ar[pr(m,r)][d]]
 def cval(l,x,y):
  if x is None:return 0 # use common leading coefficient directly at infinity
  return sub(x,l[1]) if l[0]=='v' else sub(y,Ar[pr(l[1],x)][l[2]])
 def at(l,h,P):
  x,y=P
  if x is None:
   assert l[0]==h[0]
   return 1
  c,d=cval(l,x,y),cval(h,x,y)
  if c and d:return qu(c,d)
  assert not c and not d
  if not y: assert l[0]==h[0]=='l'
  if not y:return 1
  j=qu(der(x),pr(2,y))
  return qu(1 if l[0]=='v' else sub(j,l[1]),1 if h[0]=='v' else sub(j,h[1]))
 def cover(P,Q,T):
  PP=addition(P,T); QQ=addition(Q,T)
  assert addition(P,Q)==addition(PP,QQ)
  l,h=line(P,Q),line(PP,QQ)
  return (l,h,{P,Q,PP,QQ})
 return addition,at,cover
def powerM(x,p):
 r=1
 while p:
  if p&1:r=M[r][x]
  p//=2;x=M[x][x]
 return r
f25=[powerM(x,25) for x in K]
def frob(x):
 return (None,None) if x[0] is None else (f25[x[0]],f25[x[1]])
def tensor_check(result):
 # (F+V-2)/4 integrality on the degree-two real Weil factor.
 # Independent direct bivariate coefficient/integer divisibility, using root power sums.
 def torsion(t1,t2):
  e2=(t1*t1-(t2+100))//2
  assert 2*e2==t1*t1-t2-100
  return (4*(4-t1))%16==0 and (4-2*t1+e2)%16==0
 allcount=Counter()
 for eq,T,ty,_p,_q,n1,n2,*_ in result:
  t1,t2=(32-n1)//2,(640-n2)//2
  if not torsion(t1,t2):
   allcount['Prym 2-adic']+=1
   continue
  x=T[0]; a=mul[3][x];b=add[mul[a][x]][eq[0]]
  assert b
  # E=W/<T> : y^2=z^3-2a*z^2+(a^2-4b)*z.
  a2=neg[mul[2][a]];b2=add[mul[a][a]][neg[mul[4][b]]]
  roots0=[z for z in F if mul[z][add[mul[z][add[z][a2]]][b2]]==0]
  assert (len(roots0)==3)==(b in sq)
  if len(roots0)!=3:
   allcount['E loses full 2-torsion']+=1
   continue
  allcount['remaining']+=1
 print('Exclusions',dict(allcount),flush=True)
 assert allcount=={'Prym 2-adic':32,'E loses full 2-torsion':16}
def primary_scan():
 h=Counter(); surv=[]; cf=[]
 for eq,p in curves():
  w=points(eq,K,A,M,roots)
  assert len(w)==640
  trees=[]
  for T in [U for U in p if U[1]==0]:
   a,ev,co=ell(eq,A,M,I,N)
   tr={U:a(U,T) for U in w}
   assert all(tr[tr[U]]==U and tr[U]!=U for U in w)
   # Choose one orientation for the first rational pair (global inversion has no effect on counts).
   rr=[U for U in p if w.index(U)<w.index(tr[U])]
   labelled=[('rat',U,V) for U,Q in combinations(rr,2) for V in (Q,tr[Q])]
   # An orbit of tau and Frobenius has four distinct points. Reverse weights gives an isomorphic cover.
   ix={U:i for i,U in enumerate(w)}
   for U in w:
    V=frob(U)
    if len({U,V,tr[U],tr[V]})==4 and ix[U]==min(ix[X] for X in (U,V,tr[U],tr[V])):
     labelled.append(('quad',U,V))
   local=Counter()
   for ty,U,V in labelled:
    l,r,bs=co(U,V,T)
    assert all(x is None or x<25 for x in (*l[1:],*r[1:]))
    ts=next(X for X in p if X not in bs)
    k=M[ev(l,r,ts)][ev(l,r,tr[ts])]
    assert 0<k<25
    c,= (c for c in tw if M[M[c][c]][k] in cube)
    def npoints(pts,rts):
     return sum(1 if X in bs else rts[M[c][ev(l,r,X)]] for X in pts)
    # Membership in cube must be tested in F25 for base counts, not in F625.
    n1=sum(1 if X in bs else 3*(M[c][ev(l,r,X)] in cube) for X in p)
    if n1 not in target:continue
    n2=npoints(w,root_count)
    h[ty,n1,n2]+=1
    local[ty,n1,n2]+=1
    if n2 in target[n1]:
     surv.append((eq,T,ty,U,V,n1,n2,l,r,c))
   trees.append((T,len(labelled),len(local)))
  cf.append((eq,trees))
 print('models and covers',cf,flush=True)
 print('hist',sorted(h.items()),flush=True)
 print('surviving profiles',sorted(Counter((t[2],t[5],t[6]) for t in surv).items()),flush=True)
 tensor_check(surv)
 if 'list' in sys.argv:
  for w in surv:print(w)
 return surv
if __name__=='__main__': primary_scan()
