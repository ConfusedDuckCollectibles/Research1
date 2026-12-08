from itertools import combinations
from hashlib import sha256
from pathlib import Path
def rd(n):
    return [list(map(int,l.split())) for l in open(n)]
ks={i:d for i,d,*rows in rd('kernels-walsh.txt')}
E={}
for i,d,*A in rd('all-quotients-input.txt'):
    n=1<<(11-d); assert len(A)==n+16 and ks[i]==d and i not in E
    E[i]=(d,A[:n],A[n:])
assert E.keys()==ks.keys()
V=set()
for i,d,*Q in rd('all-quotients-cert.txt'):
    dd,A,B=E[i]; assert i not in V and d==dd and len(Q)==len(A)+16;V.add(i)
    N=1<<(15-d)
    assert len({a^b for a in A for b in B})==N
    for C,L in [(A,Q[:len(A)]),(B,Q[len(A):])]:
        assert len(C)==len(set(C))==len(L)==len(set(L)) and 0 in L
        assert all(x^y in L for x,y in combinations(L,2))
        P={a for a in range(N) if all(not ((a&x).bit_count()%2) for x in L)}
        assert len(C)*len(P)==N
        assert len({a^c for a in P for c in C})==N
assert V==set(ks)
print('All 1596 pairs of quotient factors pass independent direct subgroup tiling checks.')
for n in ['all-quotients-input.txt','all-quotients-cert.txt']:
    print(n,sha256(Path(n).read_bytes()).hexdigest())
