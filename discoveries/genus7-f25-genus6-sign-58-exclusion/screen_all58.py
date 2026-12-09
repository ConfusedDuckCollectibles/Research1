"""Single-pass exact arithmetic screen; share each trace across branch counts."""
from screen58 import closed, numerator, parts, realize, product2
from collections import defaultdict
from itertools import islice
from pathlib import Path
import sys

polys, dest = sys.argv[1:3]
out = Path(dest)
out.mkdir(exist_ok=True)
maxrows = int(sys.argv[3]) if len(sys.argv)>3 else None
valid_z = range(0,11,2)
simple = defaultdict(list)
for b in parts(10):
    z = b.count(1)
    if z in valid_z:
        simple[product2(b)].append((z,b))
# Mod-2 images of each shifted coefficient; XOR produces parity without
# calculating any high degree point counts for a rejected polynomial.
masks = [sum((c%2)<<i for i,c in enumerate(numerator([0]*j+[1]+[0]*(5-j)))) for j in range(6)]
assert len(set(masks)) == 6
E=closed((1,0))
C=closed((1,-10,29,-25,0,0,0,0))
files={z:(out/f'z{z}.part').open('w') for z in valid_z}
rows=dict.fromkeys(valid_z,0)
compatible=dict.fromkeys(valid_z,0)
n=0
for line in islice(open(polys),maxrows):
    n+=1
    g=tuple(map(int,line.split()))
    assert len(g)==6 and g[:2]==(1,-28)
    mask=0
    for a,b in zip(g,masks):
        if a&1:mask^=b
    if mask not in simple:continue
    h=(*g,0)
    D=closed(h)
    if min(D)<0:continue
    accepted=defaultdict(list)
    for z,s in simple[mask]:
        if realize(E,C,D,s,(1,)):
            accepted[z].append((s,(1,)))
    for z,v in accepted.items():
        files[z].write(f'{h} {v}\n')
        rows[z]+=1
        compatible[z]+=len(v)
for f in files.values(): f.close()
for z in valid_z: (out/f'z{z}.part').replace(out/f'z{z}.out')
print(n, 'polynomials;', rows, 'rows;', compatible, 'patterns')
