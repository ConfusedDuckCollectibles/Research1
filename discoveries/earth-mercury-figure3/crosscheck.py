"""Independent axis/pixel check and Gaussian Mills upper bound."""
from collections import deque
from math import exp, pi, sqrt
from pathlib import Path
import sys
from PIL import Image

root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(".")
im=Image.open(root/"fig3.png").convert("RGB")
# Manually read midpoints of the plotted 0, 1, 0.0 and 0.2 ticks.
xzero,xone,yzero,ypoint2=131.5,1560.5,499.5,345.5
seed=(1365,234)
checked=set(); region=set(); queue=deque([seed])
while queue:
    u,v=queue.popleft()
    if (u,v) in checked:
        continue
    checked.add((u,v))
    r,g,b=im.getpixel((u,v))
    if not (r>=235 and g<=30 and b<=30):
        continue
    region.add((u,v))
    queue.extend(((u-1,v),(u+1,v),(u,v-1),(u,v+1)))
assert 220<len(region)<320
lo_x=min(x for x,y in region)-5
hi_y=max(y for x,y in region)+5
min_fraction=(lo_x-xzero)/(xone-xzero)
min_delta=.2*(yzero-hi_y)/(yzero-ypoint2)
assert min_fraction>.85 and min_delta>.32
# Mills: tail(z) < exp(-z*z/2)/(z*sqrt(2*pi)), integrate (t/z)*density
# on t>=z. Permit any dependence by counting either endmember exceeding.
z=(.32-(.85*(-.25)+.15*.19))/(.85*.070+.15*.055)
p=20000*exp(-z*z/2)/(z*sqrt(2*pi))
assert p < 1.1e-9
print(f"Manual axes and flood fill: {len(region)} pixels, x >= {min_fraction:.6f}, y >= {min_delta:.6f}")
print(f"Mills/union upper bound: {p:.12g}")
