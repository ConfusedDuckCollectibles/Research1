import argparse
from collections import Counter
from itertools import combinations
from pathlib import Path

def gf(n,mod):
    q=1<<n
    def mul(x,y):
        z=0
        while y:
            if y&1:z^=x
            y>>=1;x<<=1
            if x&q:x^=mod
        return z
    def power(x,i):
        r=1
        while i:
            if i&1:r=mul(r,x)
            x=mul(x,x);i>>=1
        return r
    return mul,power

def support(n,p,path):
    m,pow=gf(n,p)
    q=1<<n
    proper={d for d in (3,5,7) if d<n and n%d==0}
    result=Path(path).read_text().splitlines()
    field={}
    for l in result:
        row=l.split()
        if row[0]=="PASS":
            x=tuple(map(int,row[2:]))
            d=len(x).bit_length()-1
            if d in proper and len(x)==1<<d and all(pow(v,1<<d)==v for v in x):
                field[d]=set(x)
    assert set(field)==proper
    X={tuple(sorted(F)) for F in field.values()}
    if n%3==0:
        F=field[3] if 3 in proper else set(range(q))
        X.update(tuple(sorted((0,1,a,1^a))) for a in F-{0,1})
    expected=set(X)
    for l in result:
        row=l.split()
        if row[0]=="PASS" and int(row[1])<q:
            z=tuple(map(int,row[2:]))
            assert z in expected
            expected.remove(z)
    assert not expected
    assert result[-1].startswith(f"END {n} ")
    for Y in X:
        if len(Y)==4:
            assert all(y^z in Y for y,z in combinations(Y,2))
        # Independent quotient system: each fiber label is a functional on W.
        # Use full span masks in F2 rather than the other programs' row order.
        basis=[]; W={0:0}
        nxt=1
        for x in Y[1:]:
            z=pow(x,q-4)
            if z in W:continue
            W.update({y^z:w|nxt for y,w in list(W.items())})
            basis.append(z);nxt*=2
        k=len(basis);assert len(W)==len(Y)
        ck={}
        for i,j in combinations(range(len(Y)),2):
            v=W[pow(Y[i]^Y[j],q-4)]
            x=((v<<((i-1)*k)) if i else 0)^(v<<((j-1)*k))
            while x:
                pivot=x.bit_length()-1
                if pivot not in ck:ck[pivot]=x;break
                x^=ck[pivot]
        free=k*(len(Y)-1)-len(ck)
        assert free==(1 if k==2 else k)
    subgroup=2*q+(2*(q-1) if n%3==0 else 0)+sum((q-1)//((1<<d)-1)*(1<<d) for d in proper)
    print("COUNT",n,"subgroups",subgroup,"affine complements",subgroup*q)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument('n',type=int);p.add_argument('mod',type=int);p.add_argument('path')
    a=p.parse_args();support(a.n,a.mod,a.path)
