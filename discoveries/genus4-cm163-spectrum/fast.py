#!/usr/bin/env python3
"""Certified modular-value scan for a maximal imaginary quadratic order."""
from math import gcd
from pathlib import Path
import argparse,re
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from flint import fmpz_mat,arb,acb,acb_mat,ctx

def cat(path):
    it=iter(Path(path).read_text().split('&Gram',1)[0].splitlines())
    for line in it:
        z=re.fullmatch(r'&Hlattice \(#(\d+) <- #[^)]+\)',line)
        if not z:continue
        A=np.zeros((4,4),dtype=object);B=A.copy()
        i=int(z[1])
        for j in range(4):
            words=next(it).split()
            assert len(words)==j+1,(i,j,words)
            for k,word in enumerate(words):
                if not word.endswith('w'):
                    a,b=int(word),0
                else:
                    term=word[:-1]
                    split=re.fullmatch(r'([+-]?\d+)([+-]\d*)',term)
                    a,t=(int(split[1]),split[2]) if split else (0,term)
                    b=-1 if t=='-' else 1 if t in ('','+') else int(t)
                assert j!=k or b==0
                A[j,k],B[j,k]=a,b
                A[k,j],B[k,j]=a+b,-b
        yield i,A,B

def xgcd(a,b):
    r,R=abs(a),abs(b);u,U=1,0;v,V=0,1
    while R:
        q=r//R
        r,R=R,r-q*R;u,U=U,u-q*U;v,V=V,v-q*V
    return (u if a>=0 else -u),(v if b>=0 else -v),r

def symp(A,B,c,opt):
    J=np.block([[B,A+B],[-A,c*B]])
    T0=np.block([[2*A+B,A+(1-2*c)*B],[A+2*c*B,c*(2*A+B)]])
    assert np.all(J.T==-J) and np.all(T0.T==T0)
    assert all(fmpz_mat(T0[:r,:r].tolist()).det()>0 for r in range(1,9))
    coords=np.eye(8,dtype=int).astype(object)
    X=[];Y=[]
    while coords.shape[1]:
        U=coords.T@T0@coords
        _,M=fmpz_mat(U.tolist()).lll(transform=True,rep='gram')
        coords=coords@np.array([[int(v) for v in row] for row in M.tolist()],dtype=object).T
        pr=coords.T@J@coords
        n=coords.shape[1]
        norms=[int(coords[:,i]@T0@coords[:,i]) for i in range(n)]
        pairs=sorted((norms[i]+norms[j],max(norms[i],norms[j]),i,j)
                     for i in range(n) for j in range(i+1,n) if abs(pr[i,j])==1)
        if pairs:
            _,__,i,j=pairs[opt%len(pairs)]
            e,f=coords[:,i],coords[:,j]*pr[i,j]
            other=[coords[:,k] for k in range(n) if k not in (i,j)]
        else:
            e=coords[:,0]; other=[coords[:,j].copy() for j in range(1,n)]
            idx=next(j for j,z in enumerate(other) if e@J@z)
            other[0],other[idx]=other[idx],other[0]
            for j in range(1,len(other)):
                f,h=other[0],other[j]
                a,b=e@J@f,e@J@h
                if b:
                    u,v,d=xgcd(a,b)
                    other[0]=u*f+v*h
                    other[j]=(-b//d)*f+(a//d)*h
            f=other.pop(0);f=f*(e@J@f)
        assert e@J@f==1
        if e@T0@e>f@T0@f:
            e,f=f,-e
        coords=np.array([z-(e@J@z)*f+(f@J@z)*e for z in other],dtype=object).reshape(n-2,8).T
        X.append(e);Y.append(f)
    T=np.array(X+Y,dtype=object).T
    G=np.block([[np.zeros((4,4),dtype=int),np.eye(4,dtype=int)],[-np.eye(4,dtype=int),np.zeros((4,4),dtype=int)]])
    assert np.all(T.T@J@T==G) and abs(fmpz_mat(T.tolist()).det())==1
    return T

def E4_conf(w,method):
    if method==1:
        a=w*0
        t=a.modular_theta(w)
        return (t[1]**8+t[2]**8+t[3]**8)/2
    q=(2*w).exp_pi_i();Q=abs(q).upper();N=18
    E=1+240*sum(sum(d**3 for d in range(1,n+1) if n%d==0)*q**n for n in range(1,N+1))
    r=240*(N+1)**4*Q**(N+1)/(1-Q*(arb(N+2)/(N+1))**4)
    return E+acb(arb(0,r.upper()),arb(0,r.upper()))

def run(job):
    i,A,B,c,D,c4,mode=job
    for attempt in range(6):
        ctx.prec=448+64*(attempt//2)
        T=symp(A,B,c,mode*7+attempt)
        w=(1+acb(0,1)*arb(D).sqrt())/2
        U=acb_mat([[int(T[a,b])+int(T[a+4,b])*w for b in range(4)] for a in range(4)])
        V=acb_mat([[int(T[a,b])+int(T[a+4,b])*w for b in range(4,8)] for a in range(4)])
        Z=U.solve(V)
        assert all((Z[a,b]-Z[b,a]).contains(0) for a in range(4) for b in range(4))
        for r in range(1,5):
            assert acb_mat([[Z[a,b].imag for b in range(r)] for a in range(r)]).det().real>0
        theta=Z.theta(acb_mat([[0]]*4),square=(mode!=1))
        assert theta.ncols()==256
        th=[theta[0,j]**(8 if mode==1 else 4) for j in range(256)]
        n=(16*sum(z*z for z in th)-sum(th)**2)*(c4/E4_conf(w,1 if mode==3 else mode))**8/U.det()**8
        b=(2*n.imag/arb(D).sqrt())
        a=n.real-b/2
        aa,bb=a.unique_fmpz(),b.unique_fmpz()
        if aa is not None and bb is not None:
            return i,int(aa),int(bb),attempt,ctx.prec
    raise ArithmeticError(f"label {i} mode {mode} could not be isolated")

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('mode',type=int,choices=(1,2,3))
    ap.add_argument('--workers',type=int,default=8)
    ap.add_argument('--start',type=int,default=1)
    ap.add_argument('--stop',type=int,default=11438)
    ap.add_argument('--D',type=int,default=163)
    ap.add_argument('--c4',type=int,default=104372160)
    ap.add_argument('--catalogue',default='catalogue.txt')
    cfg=ap.parse_args()
    jobs=[(i,A,B,(cfg.D+1)//4,cfg.D,cfg.c4,cfg.mode)
          for i,A,B in cat(cfg.catalogue) if cfg.start<=i<=cfg.stop]
    assert [j[0] for j in jobs]==list(range(cfg.start,cfg.stop+1))
    with ProcessPoolExecutor(max_workers=cfg.workers) as p:
        for line in p.map(run,jobs,chunksize=1):
            print(*line,flush=True)
if __name__=='__main__':main()
