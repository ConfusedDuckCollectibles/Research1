from scan import *

def elladd(P,Q,A):
 if P is None:return Q
 if Q is None:return P
 x,y=P; X,Y=Q
 if x==X:
  if add(y,Y)==0:return None
  m=mul(add(mul(3,power(x,2)),A),int(EI[mul(2,y)]))
 else:m=mul(add(Y,neg(y)),int(EI[add(X,neg(x))]))
 X0=add(add(mul(m,m),neg(x)),neg(X))
 return (X0,add(mul(m,add(x,neg(X0))),neg(y)))
def fr(P):return None if P is None else (int(FR[P[0]]),int(FR[P[1]]))
def divseries(a,b,n=9):
 u=int(EI[b[0]]);assert u
 c=[0]*n
 for i in range(n):
  v=a[i] if i<len(a) else 0
  for j in range(1,min(i+1,len(b))):
   v=add(v,neg(mul(b[j],c[i-j])))
  c[i]=mul(v,u)
 return c
def tjet(h,R,P):
 one=[1]+[0]*8
 if P is None:
  # v=t^2*x: v^2-v^3-A*v*t^4-B*t^6=0, t=-x/y.
  v=[1,0,0,0,neg(h[1]),0,neg(h[0]),0,neg(power(h[1],2))]
  if R is None:return np.array([[0]*4+one[:5],[0,0]+v[:7],[0]+[neg(z) for z in v[:8]],pmul(v,v)]).T
  x,y=R;p=v.copy();p[2]=neg(x);q=[neg(z) for z in v];q[3]=y
  s=divseries(q,p)
  return np.array([[0,0]+one[:7],v,[0]+s[:8],pmul(s,s)]).T
 x,y=P
 if y:
  xx=[x,1]+[0]*8
  yy=t_sqroot([coeff_at(h,x,i) for i in range(9)],y)
 else:
  xx=x_at_branch(h,x)
  yy=[0,1]+[0]*8
 if R is None:return np.array([one,xx[:9],yy[:9],pmul(xx,xx)]).T
 u,w=R;num=yy.copy();num[0]=add(num[0],w);den=xx.copy();den[0]=add(den[0],neg(u))
 if x!=u:
  s=divseries(num,den)
  return np.array([one,xx[:9],s,pmul(s,s)]).T
 if P!=R:
  assert num[0]==0 and den[0]==0 and y
  s=divseries(num[1:],den[1:])
  return np.array([one,xx[:9],s,pmul(s,s)]).T
 if y:
  s=divseries(num,den[1:])
 else:
  assert num[:1]==[0] and den[:2]==[0,0]
  s=divseries(num[1:],den[2:])
 return np.array([[0,0]+one[:7],[0,0]+xx[:7],[0]+s[:8],pmul(s,s)]).T
projs=np.array([(1,a,b,c) for a,b,c in product(K,repeat=3)]+[(0,1,a,b) for a,b in product(K,repeat=2)]+[(0,0,1,a) for a in K]+[(0,0,0,1)],dtype=np.int16)
fort=chi
qs=np.ones(625,dtype=np.int16)*-1
qs[0]=0
for y in range(1,625):qs[mul(y,y)]=1
def chars(C,J,ext=False):
 C=np.asarray(C,dtype=np.int16);J=np.asarray(J,dtype=np.int16)
 out=np.zeros((len(C),len(J)),dtype=np.int16);todo=np.ones(out.shape,dtype=bool)
 for k in range(8):
  a,b=np.nonzero(todo)
  if not len(a):break
  c=PF[C[a],J[b,k,:]]
  v=EF[EF[c[:,0],c[:,1]],EF[c[:,2],c[:,3]]]
  nz=v!=0
  if not k%2:out[a[nz],b[nz]]=qs[v[nz]] if ext else chi[v[nz]]
  todo[a[nz],b[nz]]=False
 assert not todo.any()
 return out

def scan():
 seen=set(); hist=Counter(); retained=Counter(); high=[]
 for A,B in product(K,repeat=2):
  if (A,B) in seen:continue
  for u in range(1,25):seen.add((mul(power(u,4),A),mul(power(u,6),B)))
  if not add(mul(4,power(A,3)),mul(2,power(B,2))):continue
  h=(B,A,0,1)
  pts=[None]+[(x,y) for x in K for y in roots[val(h,x)] if y<25]
  if len(pts)!=32:continue
  ext=[None]+[(x,y) for x in range(625) for y in roots[val(h,x)]]
  assert len(ext)==640
  tor=[p for p in pts if p is not None and p[1]==0]
  doubles={elladd(p,p,A) for p in pts}
  seenR=set(); Rs=[]
  for s in pts:
   if s in seenR:continue
   Rs.append(s)
   for d in doubles:seenR.add(elladd(s,d,A))
  print("E",A,B,"R",Rs,"T",tor,flush=True)
  for R in Rs:
   J=[tjet(h,R,P) for P in pts]
   U=chars(projs,J)
   D=U.sum(axis=1)
   I=np.flatnonzero(abs(D)==20)
   if not len(I): continue
   for T in tor:
    Ipts=[p for p in ext if fr(p)==elladd(p,T,A)]
    assert len(Ipts)==32
    Ii=[p for p in Ipts if p<elladd(p,T,A)]
    assert len(Ii)==16
    rp=[(i,j) for i,P in enumerate(pts) for j,Q in enumerate(pts) if i<j and Q==elladd(P,T,A)]
    assert len(rp)==16
    split=np.ones((len(I),32),dtype=np.int16)+np.sign(D[I])[:,None]*U[I]
    # A nonsquare constant from F25 becomes square over F625.
    inert=1+chars(projs[I],[tjet(h,R,P) for P in Ii],True)
    out=inert.sum(axis=1)
    for i,j in rp:out=out+split[:,i]*split[:,j]
    hist.update(map(int,out))
    bad=np.zeros(len(I),dtype=bool)
    for i,j in rp:bad|=(U[I,i]==0)&(U[I,j]==0)
    retained.update(map(int,out[~bad]))
    if out.max()>=72:
     for i in np.flatnonzero(out>=72):
      witnesses=[(pts[j],pts[k]) for j,k in rp if U[I[i],j]==0 and U[I[i],k]==0]
      assert bad[i] and witnesses, (A,B,R,T,projs[I[i]],int(out[i]))
      high.append((A,B,R,T,tuple(map(int,projs[I[i]])),int(D[I[i]]),int(out[i]),witnesses))
    print("case",R,T,len(I),int(out.max()),int((out>=72).sum()),flush=True)
 print("HIST",sorted(hist.items()),flush=True)
 print("RETAINED",sorted(retained.items()),flush=True)
 print("HIGH",high[:70],flush=True)
if __name__=="__main__":scan()
