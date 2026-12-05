"""Read the original publisher PDF or arXiv v2 from a local path.
Output is an independent vector-path extraction, not the authors' code.
"""
import sys
import fitz
import numpy as np
import hashlib
from pathlib import Path
from check import calc

layouts = {
    'd628dbca2613f68f8d8271ce378a9c3c5de834b9d0852a625647716dcf3742f9': (5,139.782806,34.303924,173.433502,40.172256),
    '532360cb24db9a4d5f830fed9199f2ab065aabb7a0979fe2799c113d10792b09': (7,141.063644,34.301283,183.988083,40.169861),
}
path = sys.argv[1]
digest = hashlib.sha256(Path(path).read_bytes()).hexdigest()
page,x0,dx,y0,dy = layouts[digest]
pdf = fitz.open(path)
p = pdf[page]
blue=[g for g in p.get_drawings() if g['color']==(0.,0.,0.5019607543945312)]
a=max(blue,key=lambda g:len(g['items']))
pts=sorted(set((v.x,v.y) for item in a['items'] for v in item[1:]))
z=np.array([(x-x0)/dx+2 for x,y in pts])
mu=np.array([25.2+(y-y0)/dy for x,y in pts])
print('z, figure, reconstructed printed Eq. 9, matched AB intrinsic, matched AB blurred')
r=[]
for zz in [2,3,4,5,5.5,6,7.5,8,9,10,11,12]:
 m=float(np.interp(zz,z,mu))
 raw,corr,blur=calc(zz)[1:4]
 print(zz,*(round(x,6) for x in [m,raw,corr,blur]))
 r.append(raw-m)
print('figure 25.2 crossing',np.interp(25.2,mu,z))
assert max(map(abs,r))<.03
assert 7.47<np.interp(25.2,mu,z)<7.50
