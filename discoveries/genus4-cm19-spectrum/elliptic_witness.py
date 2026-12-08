"""Search and check explicit genus-four covers of the trace +1 elliptic curve over F5."""
import numpy as np
from itertools import product
from sympy import Poly, symbols, gcd
from explicit_witness import field
def points(n):
    q,mod,add,mul,power=field(n)
    roots={}
    for y in range(q):roots.setdefault(mul(y,y),[]).append(y)
    rows=[]
    for x in range(q):
        xx=mul(x,x)
        xxx=mul(x,xx)
        ys=roots.get(add(add(xxx,mul(x,3)),2),[])
        for y in ys: rows.append([1,x,xx,y,mul(x,y),xxx])
    powers=np.array([5**i for i in range(n)],dtype=np.int64)
    array=np.array(rows,dtype=np.int64)
    # No carries: represent coefficients and basis values over F5;
    # the scalars of f lie in the prime field.
    digs=(array[:,:,None]//powers[None,None,:])%5
    char=np.full(q,-1,dtype=np.int64)
    for y in range(1,q):char[mul(y,y)]=1
    char[0]=0
    return q,mod,digs,char,powers
def counts(n,ws):
    q,mod,B,C,P=points(n)
    A=[]
    for k in range(0,len(ws),136):
        w=ws[k:k+136]
        vals=((np.einsum('wc,pcd->wpd',w,B)%5)@P).astype(np.int64)
        # Contribution from infinity is 1+chi(c_6) for the pole order six.
        d=len(B)+C[vals].sum(axis=1)+1+np.where(w[:,-1],C[w[:,-1]],0)
        A.extend(map(int,d))
    return np.array(A),mod
if __name__=='__main__':
    ws=np.array([v+(a,) for v in product(range(5),repeat=5) for a in (1,2)]+[v+(a,0) for v in product(range(5),repeat=4) for a in (1,2)],dtype=np.int64)
    z=symbols('z')
    ts=[2,1]
    for n in range(2,8):ts.append(ts[-1]-5*ts[-2])
    for n in range(1,5):
        cs,m=counts(n,ws);target=5**n+1-4*ts[n];ws=ws[cs==target]
        print(n,m,target,len(ws),flush=True)
    for r in ws:
        c=[int(a) for a in r]
        A=c[0]+c[1]*z+c[2]*z**2+c[5]*z**3; B=c[3]+c[4]*z
        f=Poly(A*A-B*B*(z**3+3*z+2),z,modulus=5)
        if f.degree() in (5,6) and gcd(f,f.diff()).degree()==0:
            print('Witness coefficients',c,'squarefree norm polynomial',f.as_expr())
            print('F78125 trace',ts[7],'and count',5**7+1-4*ts[7])
            break
    else: print('No explicit witness of this squarefree-norm type')
