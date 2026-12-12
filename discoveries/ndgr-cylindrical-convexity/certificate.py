"""Exact rational certificate for the cylindrical residual inequalities.
Use --generate to regenerate a candidate certificate with scipy; replay only uses stdlib.
"""
import sys,json,zipfile,io,math
from fractions import Fraction as F
from pathlib import Path
CASES=['ESO563-G021','F583-1','NGC1090']
def data(label):
 with zipfile.ZipFile('used.zip') as z:
  s=z.read('sparc_database/'+label+'_rotmod.dat').decode()
 return [list(map(F,l.split()[:6])) for l in s.splitlines() if l.strip() and not l.startswith('#')]
def system(name,signed,con):
 d=data(name); n=len(d)
 r,v,s,g,m,b=zip(*d); vmax=max(v)
 A=[]; RHS=[]
 V=[]
 for i in range(n):
  row=[F(int(i==j)) for j in range(n)]+[-m[i]**2/vmax**2,-b[i]**2/vmax**2]
  V.append(row)
 bg=[g0*(abs(g0) if signed else g0)/vmax**2 for g0 in g]
 def sub(U,W,t=F(1)):return [(a-b)/t for a,b in zip(U,W)]
 for i in range(n-1):
  h=r[i+1]-r[i];A.append(sub(V[i+1],V[i],h));RHS.append((bg[i+1]-bg[i])/h)
 if con:
  for i in range(n-2):
   A.append(sub(A[i+1],A[i]));RHS.append(RHS[i+1]-RHS[i])
 ub=[((x+1000*y)/vmax)**2 for x,y in zip(v,s)]+[F(10),F(10)]
 assert n<=100
 return A,RHS,ub,vmax,v,s
def certificate(name,signed,con,sp,dual):
 A,rhs,ub,vmax,v,s=system(name,signed,con)
 n=len(v); assert len(sp)==n and len(dual)==len(rhs)
 a=[F(x,10000) for x in sp]; lam=[F(z,10**11) for z in dual];assert min(a)>0 and min(lam)>=0
 g=[vmax**2*(1-x/y)/(n*z*z) for x,y,z in zip(v,a,s)]+[F(0),F(0)]
 c=sum((x-y)**2/(n*z*z)-gg*(y/vmax)**2 for x,y,z,gg in zip(v,a,s,g))
 eta=[h-sum(row[i]*l for row,l in zip(A,lam)) for i,h in enumerate(g)]
 lower=c+sum(l*h for l,h in zip(lam,rhs))+sum(min(F(0),t)*u for t,u in zip(eta,ub))
 return lower
def gen(name,signed,con):
 import numpy as np
 from scipy.optimize import LinearConstraint,linprog,minimize
 Ab,Rhs,ub,vmax,v,s=system(name,signed,con)
 n=len(v); A=np.array(Ab,dtype=float); r=np.array(Rhs,dtype=float); vmax=float(vmax)
 vv=np.array(v,dtype=float)/vmax; ss=np.array(s,dtype=float)/vmax
 def y(x):return np.sqrt(x[:n])
 def f(x):return sum(((y(x)-vv)/ss)**2)/n
 def grad(x):return np.r_[(1-vv/y(x))/ss**2/n,0,0]
 bd=[(1e-12,float(m)) for m in ub[:n]]+[(0,10)]*2
 x0=np.r_[np.linspace(2,3,n),0,0]
 sl=minimize(f,x0,jac=grad,method='SLSQP',bounds=bd,constraints=LinearConstraint(A,r,np.inf),options={'maxiter':240,'ftol':1e-10})
 if not sl.success: print(name,signed,con,sl.message,file=sys.stderr)
 vt=np.maximum(1,np.rint(y(sl.x)*vmax*10000)).astype(int)
 G=np.r_[ (1-vv/(vt/10000/vmax))/ss**2/n,0,0]
 lp=linprog(G,A_ub=-A,b_ub=-r,bounds=[(0,h) for _,h in bd],method='highs')
 assert lp.success
 lam=np.rint(np.maximum(0,-lp.ineqlin.marginals)*10**11).astype(np.int64)
 return [str(t) for t in vt],[str(t) for t in lam]
if __name__=='__main__':
 if '--generate' in sys.argv:
  Q=[]
  for k in CASES:
   for sg in [1,0]:
    for cv in [0,1]:
     a,b=gen(k,sg,cv)
     Q.append([k,sg,cv,list(map(int,a)),list(map(int,b))])
  Path('cert.json').write_text(json.dumps(Q,indent=1)+'\n')
 for name,sg,cv,sp,dual in json.loads(Path('cert.json').read_text()):
  low=certificate(name,sg,cv,sp,dual)
  print(name,sg,cv,math.floor(low*100000)/100000)
