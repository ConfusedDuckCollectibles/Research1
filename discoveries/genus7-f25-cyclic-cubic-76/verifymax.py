from cycgen import *
from functools import lru_cache
from collections import Counter
def line(a,b):
 p,q=PP[a],PP[b]
 if p is None or q is None:return []
 m=slope(p,q)
 if m is None:return [('v',p[0],1)]
 rr=join(p,q)
 return [('l',(A[p[1]][Fneg(M[m][p[0]])],m),1),('v',rr[0],-1)]
def placecomp(d,j):
 k,_,orb=(P2 if d==2 else P3)[j]
 if len({x for x,y in orb})<d:
  assert d==2 and k==0
  return [('v',orb[0][0],1)]
 sz,ad,ne,mu=field(d,eta if d==2 else cube)
 v=[0]*d
 for a,y in orb:
  C=[1];den=1
  for b,_ in orb:
   if b==a:continue
   den=mu(den,ad(a,ne(b)));tmp=[0]*(len(C)+1)
   for i,z in enumerate(C):tmp[i]=ad(tmp[i],mu(z,ne(b)));tmp[i+1]=ad(tmp[i+1],z)
   C=tmp
  w=mu(y,pw(den,sz-2,mu))
  for i in range(d):v[i]=ad(v[i],mu(w,C[i]))
 assert max(v)<25
 h=[('l',tuple(v),1)]
 if k:h.append(('v',PP[k][0],-1))
 return h
@lru_cache(None)
def curveparts(r,e,i,j,k,b,l,tw):
 if r==1:
  pairs=[(P2[i][0],placecomp(2,i)),(P3[j][0],placecomp(3,j))]
  if e:pairs.append(pairs[-1])
 else:
  pairs=[(z,[]) for z in (i,j,k)]
  if e:pairs+=pairs
  pairs.append((P2[b][0],placecomp(2,b)))
 parts=[];z=0
 for y,w in pairs:parts+=w+line(z,y);z=J[z][y]
 ll=J[l][l]
 assert J[ll][l]==z
 parts.extend((t,c,-ex)for t,c,ex in line(l,l)+line(ll,l))
 return parts
def counts(parts,tw,d):
 if d==1: sz,ad,ne,mu=25,Fadd,Fneg,Fmul
 else:sz,ad,ne,mu=field(d,eta)
 def inv(x):assert x;return pw(x,sz-2,mu)
 def ep(p,x):
  y=0
  for a in reversed(p):y=ad(mu(y,x),a)
  return y
 def bd(a,j):return [ad(pw(a,3,mu),C),mu(3,mu(a,a)),mu(3,a),1,0][j]
 def cyc(px,py,P):
  a=px
  Y=[py]
  for j in range(1,5):
   r=bd(a,j)
   for i in range(1,j):r=ad(r,ne(mu(Y[i],Y[j-i])))
   Y.append(mu(r,inv(mu(2,py))))
  return Y
 def lead(op,v,P):
  if op=='v':
   if P is None:return -2,1
   a,b=P
   if a!=v:return 0,ad(a,ne(v))
   return (1,1) if b else (2,inv(bd(a,1)))
  c=list(v)+[0]*(3-len(v));a0,a1,a2=c
  if P is None:return (-4,ne(a2)) if a2 else (-3,1)
  a,y=P;val=ad(y,ne(ep(c,a)))
  if val:return 0,val
  if not y:return 1,1
  Y=cyc(a,y,P);v=[ad(a1,mu(2,mu(a2,a))),a2,0,0]
  ans=next((i,z) for i in range(1,5) if (z:=ad(Y[i],ne(v[i-1]))))
  return ans
 multiplier=next(x for x in range(1,25) if ch[x]==(-tw)%3)
 # Compute the cube class from one finite representative. Degree 2 embeds the base.
 n=0;cls=Counter()
 for P in [None]+ec(C,mu,ad,sz):
  s=0;leadprod=multiplier
  for opt,v,ex in parts:
   o,w=lead(opt,v,P);s+=o*ex
   leadprod=mu(leadprod,pw(w,ex%(sz-1),mu))
  if s%3:n+=1;cls["ramified"]+=1
  elif pw(leadprod,(sz-1)//3,mu)==1:n+=3;cls["split"]+=1
  else:cls["inert"]+=1
 return n,dict(cls)
if __name__=='__main__':
 H=Counter()
 for l in open('cycmax.out'):
  if not l.startswith('hit '):continue
  z=tuple(map(int,l.split()[1:]))
  p=curveparts(*z);n1,c1=counts(p,z[-1],1);assert n1 in (70,73,76),(z,n1,c1)
  n2,c2=counts(p,z[-1],2);H[n1]+=1
  print('verified',z,n1,n2,c1,c2,flush=True)
 assert H=={70:1,73:1,76:2}
 print('Four explicit cyclic witness counts:',dict(sorted(H.items())))
