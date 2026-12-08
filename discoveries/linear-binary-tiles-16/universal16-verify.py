from hashlib import sha256
from itertools import combinations
from pathlib import Path
def read(n):
    return list(map(int,n.split()))
def digest(name):
    return sha256(Path(name).read_bytes()).hexdigest()
A = Path('kernels-direct-all.txt').read_bytes()
B = Path('kernels-walsh-all.txt').read_bytes()
assert A==B
k={n:(d,R,K) for n,d,R,*K in map(read,A.decode().splitlines())}
assert len(k)==5983 and set(k)==set(range(1,5984))
seen=set()
for n,d,nodes,*Q in map(read,Path('universal16.txt').read_text().splitlines()):
    dd,_,K=k[n]
    assert n not in seen
    seen.add(n)
    assert d==dd and len(K)==1<<d and len(Q)==len(set(Q))==16 and 0 in Q
    assert all((q^p) in Q for p,q in combinations(Q,2))
    assert all(q.bit_count()==8 for q in Q if q!=0)
    assert all((q&x).bit_count()%2==0 for q in Q for x in K)
    # Separate direct check: evaluation on the 16-point radius-one ball
    # gives all 16 patterns using any four independent rows of Q.
    basis=[];span={0}
    for q in Q:
        if q not in span:
            basis.append(q);span|={q^t for t in span}
    assert len(basis)==4
    images=[sum(((a&x).bit_count()&1)<<i for i,a in enumerate(basis)) for x in [0,*[1<<i for i in range(15)]]]
    assert sorted(images)==list(range(16))
assert seen==set(k)
print('Two all-code kernel extractions agree; all 5983 linear syndrome certificates verify.')
for n in ['perfect15.direct','kernels-walsh-all.txt','universal16.txt']:
    print(n,digest(n))
