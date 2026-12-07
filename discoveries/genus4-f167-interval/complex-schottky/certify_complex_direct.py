"""Certified complex Schottky nonvanishing. This is not a mod-167 test."""
import json,sys
import numpy as np
from flint import arb,acb,acb_mat,ctx
from concurrent.futures import ProcessPoolExecutor
from period import *
ctx.prec=200
def rational(q): return arb(int(q.p))/int(q.q)
def bmat(C,s):
    def pm(sg):
        ww=(1+sg*arb(5).sqrt())/2
        uu=ww-25
        bb=(acb(uu, (668-uu*uu).sqrt()*(1 if sg==1 else s)))/2
        return [[sum(rational(rd(v).coeff(w,j).coeff(b,k))*ww**j*bb**k for j in range(2) for k in range(2)) for v in row] for row in C.tolist()]
    return acb_mat(pm(1)+pm(-1))
def one(job):
    r,s=job
    H=S.Matrix([[parse(x) for x in row] for row in r['gram']])
    C=S.Matrix([[parse(x) for x in row] for row in r['basis']])
    Z=[]
    for o in range(5,10):
        basis=exact(H,C,s,o)
        T=embedding(basis,s)
        Z.append((np.min(np.linalg.eigvalsh(T.imag)),basis))
    l,P=max(Z,key=lambda a:a[0])
    U,V=bmat(P[:,:4],s),bmat(P[:,4:],s)
    Z=U.solve(V)
    lam=arb(int(90*l))/100
    assert all((Z[i,j]-Z[j,i]).contains(0) for i in range(4) for j in range(4))
    for k in range(1,5):assert acb_mat([[Z[i,j].imag-(lam if i==j else 0) for j in range(k)] for i in range(k)]).det().real>0
    a=arb.pi()*lam/4
    S0=1+2*(-a).exp()/(1-(-3*a).exp())
    L=8
    while 1:
        tail=8*(-a*(L+1)**2).exp()/(1-(-a*(2*L+3)).exp())*S0**3
        if tail<arb('1e-23'):break
        L+=1
    diag=[[((Z[j,j]*n*n)/4).exp_pi_i() for n in range(L+1)] for j in range(4)]
    off={(i,j):{n:(Z[i,j]*n/2).exp_pi_i() for n in range(-L*L,L*L+1)} for i in range(4) for j in range(i+1,4)}
    theta=[acb(0) for i in range(256)];theta[0]=acb(1)
    for x in range(L+1):
        for y in range(-L if x else 0,L+1):
            F=diag[0][x]*diag[1][abs(y)]*off[0,1][x*y]
            for z in range(-L if x or y else 0,L+1):
                G=F*diag[2][abs(z)]*off[0,2][x*z]*off[1,2][y*z]
                v=(x%4)*64+(y%4)*16+(z%4)*4
                r0=((-x)%4)*64+((-y)%4)*16+((-z)%4)*4
                for u in range(-L if x or y or z else 1,L+1):
                    W=G*diag[3][abs(u)]*off[0,3][x*u]*off[1,3][y*u]*off[2,3][z*u]
                    theta[v+u%4]+=W
                    theta[r0+(-u)%4]+=W
    err=acb(arb(0,tail.upper()),arb(0,tail.upper()))
    I=acb(0,1)
    P=(1,I,-1,-I)
    T=[]
    for h in range(16):
        for k in range(16):
            if (h&k).bit_count()%2:continue
            q=acb(0)
            for i,v in enumerate(theta):
                z=tuple((i>>(2*j))&3 for j in range(4))
                if sum((x&1)<<j for j,x in enumerate(z))!=h:continue
                q+=P[sum(x*((k>>j)&1) for j,x in enumerate(z))%4]*v
            T.append((q+err)**8)
    E=sum(T)**2
    R=(16*sum(v*v for v in T)-E)/E
    assert not R.contains(0)
    return (r['genus'],r['label'],s,L,str(lam),str(abs(R).lower()),str(R))
if __name__=='__main__':
    cats=json.load(open(sys.argv[1]))
    with ProcessPoolExecutor(max_workers=7) as pool:
        for j in pool.map(one,[(r,s) for r in cats for s in (1,-1)]):
            print(*j,flush=True)
