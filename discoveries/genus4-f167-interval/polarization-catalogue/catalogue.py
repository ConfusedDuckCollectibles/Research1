"""Parse the Hecke listings and check the candidate lattice certificates over Q."""
import argparse,json,re
from collections import Counter
from fractions import Fraction
from pathlib import Path
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form
import sympy as S
from period import w,b,rd,bar,coeff,parse
def flat(v):
    return [rd(z).coeff(b,k).coeff(w,j) for z in v for k in (0,1) for j in (0,1)]
def read(path):
    z=Path(path).read_text()
    counts={}
    for k,line in re.findall(r'^ORDERS (\d+) \[(.*?)\]',z,re.M):counts[int(k)]=tuple(map(int,line.split(',')))
    parts=re.split(r'^FORM (\d+),(\d+) AUT (\d+)\n',z,flags=re.M)
    for i,j,order,chunk in zip(parts[1::4],parts[2::4],parts[3::4],parts[4::4]):
        i,j,order=map(int,(i,j,order))
        assert counts[i][j-1]==order
        H=S.diag(1,1 if i==1 else w+2)
        assert chunk.splitlines()[0]==('GRAM [1 0; 0 1]' if i==1 else 'GRAM [1 0; 0 w+2]')
        v=[]
        for vec,ide in re.findall(r'VECTOR [^\[]+\[(.*?)\] IDEAL BASIS [^\[]+\[(.*?)\]',chunk):
            v0=S.Matrix([parse(z) for z in vec.split(", ")])
            a=[parse(z) for z in ide.split(", ")]
            assert len(a)==4
            v.extend([(v0*z).applyfunc(rd) for z in a])
        assert len(v)==8
        yield i,j,order,H,S.Matrix.hstack(*v)
def intersection(Mi):
    d=S.ilcm(*(z.q for z in Mi))
    N=d*Mi.T
    assert all(z.q==1 for z in N)
    B=hermite_normal_form(S.Matrix([[int(z) for z in r] for r in N.tolist()]))
    assert B.shape==(4,4)
    return d*B.inv().T
def orthogonal(M):
    Mi=M.inv()
    A=intersection(Mi[:,:4]);B=intersection(Mi[:,4:])
    K=Mi*S.diag(A,B)
    assert all(z.q==1 for z in K)
    n=abs(int(K.det()))
    Q=smith_normal_form(K,domain=S.ZZ)
    factors=[abs(int(Q[i,i])) for i in range(8) if abs(Q[i,i])>1]
    return n,factors
def certify(H,C):
    M=S.Matrix.hstack(*(S.Matrix(flat(v)) for v in [C[:,j] for j in range(C.cols)]))
    assert M.shape==(8,8)
    Mi=M.inv()
    for a in (w,b):
        N=S.Matrix.hstack(*(S.Matrix(flat((a*C[:,j]).applyfunc(rd))) for j in range(8)))
        assert all(z.q==1 for z in Mi*N)
    V=(C.applyfunc(bar).T*H.applyfunc(bar)*C).applyfunc(rd)
    assert V.applyfunc(bar).T==V
    for z in V:
        assert all(q.q==1 for q in flat([z]))
    for e in (1,w):
        J=V.applyfunc(lambda z:coeff(rd(e*z)))
        assert J==-J.T and J.det()==1 and all(z.q==1 for z in J)
    n=int(S.ilcm(*(z.q for z in Mi)))
    deg=abs(int((n*Mi).det()))
    assert n%167!=0 and deg%167!=0
    return n,deg,*orthogonal(M)
def main():
    p=argparse.ArgumentParser()
    p.add_argument('paths',nargs='+')
    p.add_argument('--emit',type=Path)
    args=p.parse_args()
    mass=Counter(); sizes=Counter(); out=[]
    for i,j,order,H,C in (z for path in args.paths for z in read(path)):
        mass[i]+=Fraction(1,order);sizes[(i,order)]+=1
        if order!=2: continue
        n,d,k,e=certify(H,C)
        print("survivor",i,j,"integer isogeny",n,"degree",d,"orthogonal gluing",k,e)
        out.append(dict(genus=i,label=j,n=n,degree=d,gluing=k,gluing_invariants=e,gram=[list(map(str,row)) for row in H.tolist()],
                        basis=[list(map(str,row)) for row in C.tolist()]))
    print("sizes",sorted(sizes.items()));print("mass",sorted(mass.items()))
    if args.emit: args.emit.write_text(json.dumps(out,indent=1)+"\n")
if __name__=='__main__':main()
