from functools import reduce
from operator import xor
from hashlib import sha256
def load(path,reversed_bits):
    out=[]
    for l in open(path):
        v=list(map(int,l.split()))
        assert len(v)==4
        if reversed_bits:v=[int(f'{x:010b}'[::-1],2) for x in v]
        sig=tuple(sorted(reduce(xor,[z for i,z in enumerate(v) if (m>>i)&1],0) for m in range(16)))
        assert len(set(sig))==16
        out.append(sig)
    assert len(out)==len(set(out))==1680
    return sorted(out)
one=load('cubic-four-bad.txt',False);two=load('cubic-four-replay-bad.txt',True)
assert one==two
print('Exact agreement of all 1680 negative row spaces',sha256(repr(one).encode()).hexdigest())
a={int(l.split()[0]) for l in open('affine-four-full.out') if l.split()[0].isdigit() and l.split()[1]=='affine'}
assert a==set(range(1680))
print('Each negative is a verified affine image of the unique exceptional graph.')
