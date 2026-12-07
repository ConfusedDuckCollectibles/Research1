"""Stage exact symplectic bases for quartic-CM binary Hermitian forms."""
import numpy as np
import sympy as S
from functools import lru_cache
from pathlib import Path
import re
w,b=S.symbols('w b')
G=(b*b-(w-25)*b+167,w*w-w-1)
@lru_cache(None)
def rd(f):
    return S.expand(S.rem(S.rem(S.expand(f),G[0],b),G[1],w))
def bar(f): return rd(f.subs(b,w-25-b))
def tr(f):
    f=rd(f); q=rd(2*f.coeff(b,0)+(w-25)*f.coeff(b,1))
    return 2*q.coeff(w,0)+q.coeff(w,1)
def coeff(f):
    return rd(f).expand().coeff(b,1).coeff(w,1)
def parse(s):
    return S.sympify(s.replace('//','/').replace('^','**'),locals={'w':w,'b':b})
def exact(H,C,emb,opt=0):
    from flint import fmpz_mat
    # Exported H follows Hecke's convention, linear in the row first entry.
    H=H.applyfunc(bar)
    V=(C.applyfunc(bar).T*H*C).applyfunc(rd)
    m=w if emb==1 else 1
    J=V.applyfunc(lambda z:coeff(rd(m*z)))
    W=V.applyfunc(tr)
    g=C.rows*2
    assert J== -J.T and J.det()==1
    assert all(z.q==1 for z in J)
    cols=[S.eye(2*g)[:,i] for i in range(2*g)]
    X=[];Y=[]
    gg=lambda e,f:(e.T*J*f)[0]
    while cols:
        M=S.Matrix.hstack(*cols)
        G=M.T*W*M
        assert all(z.q==1 for z in G)
        _,U=fmpz_mat([[int(z) for z in r] for r in G.tolist()]).lll(transform=True,rep="gram")
        T=S.Matrix([[int(U[i,j]) for j in range(U.ncols())] for i in range(U.nrows())])
        M=M*T.T
        cols=[M[:,j] for j in range(M.cols)]
        pairs=sorted(((l.T*W*l)[0]+(r.T*W*r)[0],i,j) for i,l in enumerate(cols)
                       for j,r in enumerate(cols) if i<j and abs(gg(l,r))==1)
        if pairs:
            _,i,j=pairs[opt%len(pairs)]
            v=cols.pop(j);e=cols.pop(i)
            if gg(e,v)<0:v=-v
            cols=[h-gg(e,h)*v+gg(v,h)*e for h in cols]
            X.append(e);Y.append(v)
            continue
        e=cols.pop(0)
        idx=next(i for i,v in enumerate(cols) if gg(e,v))
        cols[0],cols[idx]=cols[idx],cols[0]
        for j in range(1,len(cols)):
            a,c=gg(e,cols[0]),gg(e,cols[j])
            if not c:continue
            i,l,d=S.gcdex(a,c)
            f,h=cols[0],cols[j]
            cols[0]=i*f+l*h;cols[j]=-c//d*f+a//d*h
        f=cols.pop(0)
        if gg(e,f)<0:f=-f
        assert gg(e,f)==1
        cols=[v-gg(e,v)*f+gg(f,v)*e for v in cols]
        X.append(e);Y.append(f)
    T=S.Matrix.hstack(*X,*Y)
    I=S.eye(g)
    assert abs(T.det())==1
    assert T.T*J*T==S.BlockMatrix([[S.zeros(g),I],[-I,S.zeros(g)]]).as_explicit()
    return C*T
def embedding(C,sign):
    w0,w1=(1+np.sqrt(5))/2,(1-np.sqrt(5))/2
    def place(wr,sg):
        br=((wr-25)+sg*1j*np.sqrt(668-(wr-25)**2))/2
        return np.array(C.subs({w:wr,b:br}),complex)
    Z=np.vstack((place(w0,1),place(w1,sign)))
    A=Z[:,:4];B=Z[:,4:]
    Q=np.linalg.solve(A,B)
    assert np.max(np.abs(Q-Q.T))<1.e-5
    assert np.min(np.linalg.eigvalsh(Q.imag))>0
    return Q
def test():
    I=S.eye(2)
    O=I.row_join(w*I).row_join(b*I).row_join((w*b)*I)
    for sign in (1,-1):
        Q=embedding(exact(I,O,sign),sign)
        print(sign,'minimum eigenvalue of Im(tau)',np.min(np.linalg.eigvalsh(Q.imag)))
if __name__=='__main__':test()
