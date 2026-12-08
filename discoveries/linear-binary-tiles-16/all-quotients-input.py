from pathlib import Path
data={}
for line in open('kernels-direct.txt'):
    id,d,r,*M=map(int,line.split())
    data[id]=(r,d,M)
assert len(data)==1596
def normalize(x,piv):
    for i in sorted(piv,reverse=True):
        if x>>i&1:x^=piv[i]
    return x
for j,line in enumerate(open('perfect15.direct'),1):
    if j not in data:continue
    r,d,M=data[j];P={}
    for x in M:
        x=normalize(x,P)
        if x:P[x.bit_length()-1]=x
    assert len(P)==d
    bits=[i for i in range(15) if i not in P]
    qtable={y:sum(((y>>k)&1)<<l for l,k in enumerate(bits)) for y in range(32768) if y & sum(1<<k for k in P)==0}
    def qt(x):return qtable[normalize(x,P)]
    E=set()
    C0=None
    for s in line.split():
        v=int(s,16);v=(v&7)|((v&65520)>>1)
        if C0 is None:C0=v
        E.add(qt(v^C0))
    T={0}|{qt(1<<k) for k in range(15)}
    assert len(T)==16 and len(E)==1<<(11-d) and len({x^y for x in T for y in E})==1<<(15-d)
    print(j,d,*sorted(E),*sorted(T))
