"""Exact low-degree arithmetic table for one rational branch count."""
from ast import literal_eval
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import sys
import json
from collections import Counter
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from screen58 import closed

@lru_cache(None)
def branch(text,z):
    ans=set()
    for p,t in literal_eval(text):
        assert t==(1,) and p.count(1)==z and sum(p)==10
        ans.add(tuple(p.count(i) for i in (1,2,3)))
    return ans

def main(z,source,out):
    z=int(z)
    keys=set();cnt=0; periodic=0
    for line in open(source):
        p,sep,tail=line.rstrip().partition(") ")
        assert sep
        h=tuple(map(int,p[1:].split(", ")))
        assert h[:2]==(1,-28) and h[-1]==0
        b,c=h[2:4]
        n1,n2,n3=58,102+2*b,12394+24*b+3*c
        if cnt%8191==0:
            w=closed(h)
            assert (w[1],w[1]+2*w[2],w[1]+3*w[3])==(n1,n2,n3)
            periodic+=1
        cnt+=1
        keys.update((n1,n2,n3,*v) for v in branch(tail,z))
    assert cnt and keys
    d=Path(out);d.mkdir(exist_ok=True)
    for name,s in (
      ('full.txt',sorted(keys)),
      ('early.txt',sorted({(b,d,e) for a,b,c,d,e,f in keys})),
    ):
        t=d/(name+'.part');here=d/name
        t.write_text(''.join(' '.join(map(str,k))+'\n' for k in s))
        t.replace(here)
    print(json.dumps({'z':z,'rows':cnt,'signatures':len(keys),'early':len((d/'early.txt').read_text().splitlines()),'newton_reference_checks':periodic,'sha256':sha256((d/'full.txt').read_bytes()).hexdigest()}),flush=True)

if __name__=='__main__': main(*sys.argv[1:])
