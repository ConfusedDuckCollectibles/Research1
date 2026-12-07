"""Optional verified C++ acceleration for the cap-154 checker."""
from ctypes import CDLL,c_void_p,c_int
from pathlib import Path
import random
import numpy as np

def install(ns,schema,base,compare=True):
    lib=CDLL(str(base/'rank154_native.so'))
    lib.bounds154.argtypes=[c_int,c_void_p,c_void_p,c_void_p,c_void_p,c_void_p,c_int,c_void_p,c_void_p,c_void_p,c_void_p]
    lib.bounds154.restype=c_int
    lib.rankrows154.argtypes=[c_void_p,c_void_p,c_void_p,c_void_p]
    lib.rankrows154.restype=None
    encode=lambda seq:np.frombuffer(b''.join(n.to_bytes(64,'little') for n in seq),dtype=np.uint64)
    down=encode(ns['down9'])
    up=encode(ns['up9'])
    uh=np.ascontiguousarray([z[2] for z in ns['cubeEdges']],dtype=np.int16)
    lh=np.ascontiguousarray([z[3] for z in ns['cubeEdges']],dtype=np.int16)
    c=np.ascontiguousarray(ns['codes'],dtype=np.int32)
    def b(words,slabs):
        def sortset(words):
            return [0]+sorted(set(words),key=int.bit_count)+[ns['U9']]
        ordered=sortset(words)
        args=encode(ordered)
        prefix=encode(next(w for w in words if w.bit_count()==y[0]) for y in slabs)
        cut=np.asarray([y[0] for y in slabs],dtype=np.int16)
        lo,hi=np.empty(512,dtype=np.int16),np.empty(512,dtype=np.int16)
        valid=lib.bounds154(len(ordered),args.ctypes.data,down.ctypes.data,up.ctypes.data,
                            uh.ctypes.data,lh.ctypes.data,len(cut),prefix.ctypes.data,cut.ctypes.data,
                            lo.ctypes.data,hi.ctypes.data)
        return lo,hi,valid
    def rr(lo,hi,rhs):
        lib.rankrows154(lo.ctypes.data,hi.ctypes.data,c.ctypes.data,rhs.ctypes.data)
    ns.update(native_bounds154=b,native_rankrows154=rr)
    s=schema[schema.index('def extpack('):schema.index('\ndef flatten(')]
    start=s.index('    lo,hi,exact=rank_bounds(words)')
    end=s.index('    exact_indices=',start)
    s=s[:start]+'''    lo,hi,valid=native_bounds154(words,slabs)
    rhs=np.full(len(expanded_rows),missing,dtype=np.int16)
    if not valid:
        rhs[zero]=1
        return expanded_rows[:1],rhs[:1],rhs
'''+s[end:]
    old='''    rank_lower=lo[None,:]-hi[:,None]
    pos=rank_lower>0
    np.maximum.at(rhs,codes[pos],rank_lower[pos])'''
    assert old in s
    s=s.replace(old,'    native_rankrows154(lo,hi,rhs)').replace('def extpack(','def extpack_fast(')
    exec(compile(s,'exact native rank wrapper','exec'),ns)
    plain=ns['extpack']
    fast=ns['extpack_fast']
    if compare:
        rng=random.Random(1542026)
        D=ns['D']; E=ns['E'];live=ns['live']; K=ns['K']; inds=ns['indices']; slabs_of=ns['slabs_of']
        for _ in range(110):
            i=rng.randrange(len(D));a=rng.choice(list(inds(live[i])))
            st,m,W,_=D[i][a]
            words=[v for n,v in W];slabs=list(slabs_of(K[i],st,m))
            j=rng.choice([j for j in range(len(D)) if j!=i])
            others=list(inds(E[i,j][a]&live[j]))
            if others:
                st,m,W,_=D[j][rng.choice(others)]
                words.extend(v for n,v in W);slabs.extend(slabs_of(K[j],st,m))
            x=plain(words,slabs);y=fast(words,slabs)
            assert all(np.array_equal(u,v) for u,v in zip(x,y)),(i,a,j)
        print('Native rank kernel matched 110 complete dense-row tables',flush=True)
    ns['extpack']=fast
