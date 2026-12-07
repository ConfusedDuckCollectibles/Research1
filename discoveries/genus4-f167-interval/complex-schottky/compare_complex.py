"""Verify two certified complex Schottky screens intersect and exclude zero."""
import re,sys
from pathlib import Path
from flint import arb,acb,ctx
ctx.prec=200
def read(path):
    out={}
    for s in Path(path).read_text().splitlines():
        key=tuple(map(int,s.split()[:3]))
        z=re.search(r"(\[[^\]]+\])\s+\+\s+(\[[^\]]+\])j$",s)
        assert z is not None,(path,s)
        val=acb(arb(z[1]),arb(z[2]))
        assert not val.contains(0) and abs(val)>arb("7.6e-6")
        assert key not in out
        out[key]=val
    return out
a,b=map(read,sys.argv[1:])
assert a.keys()==b.keys() and len(a)==52
assert all(a[k].overlaps(b[k]) for k in a)
print("All 52 intervals overlap independently and exclude zero.")
print("Minimum certified |Schottky ratio| >",7.6e-6)
