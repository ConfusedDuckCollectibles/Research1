from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
import sys

figure = Path(sys.argv[1] if len(sys.argv) > 1 else "fig4.png")
expected = "f75dccdad9928498972d2fee47aee2cb6d44302a7bd2a5e738f6e122bb3767d6"
if sha256(figure.read_bytes()).hexdigest() != expected:
    raise ValueError("Figure bytes differ from the checked publisher PNG; recalibrate before proceeding.")
for b in ("2.3","2.5","1.8","2.0","3.1"):
    b=Q(b); d=Q('2.69')
    rng=((b-Q('.05'))*d,(b+Q('.05'))*d)
    print("slope",float(b),"delta",float(b*d),"rounding range",tuple(map(float,rng)),"warming for 16 pp",float(16/b))
print("slope implied by 16 pp at 2.69 C",float(16/Q('2.69')))
print("hypothetical baseline needed for 16% relative increase",float(Q('2.3')*Q('2.69')/Q('.16')))
print("treatment-only interpolation at +2.69 air; illustrative, not regional")
for control, plus2, plus4 in [("0.94","2.55","3.89"),("1.01","1.42","1.91")]:
    d=Q(plus2)-Q(control)+Q(".69")/2*(Q(plus4)-Q(plus2))
    print(float(d),float(Q('2.3')*d))
# Calibrate to axis tick medians; fit the dashed black pooled regression,
# not the cloud of individual observations nor the colored treatment fits.
from PIL import Image
import numpy as np
from scipy.ndimage import label
a=np.asarray(Image.open(figure).convert("RGB"))
xs=np.array([1185,1259,1332.5,1406.5])
xt=np.array([-5,0,5,10])
ys=np.array([1132,1010.5,888.5,767])
yt=np.array([0,25,50,75])
sx,ix=np.polyfit(xs,xt,1); sy,iy=np.polyfit(ys,yt,1)
Y,X=np.indices(a.shape[:2])
# Broad diagonal bounding strip selected from outside point and axis areas.
# Neither the printed slope nor a derived physical slope enters the fit.
m=(X>=1125)&(X<=1460)&(Y>813)&(Y<1090)&(np.abs(Y-(1084-(X-1128)*.778))<13)&(a.max(axis=-1)<55)
L,k=label(m,structure=np.ones((3,3),int)); cen=[]
for j,n in enumerate(np.bincount(L.ravel())):
    if j and n>=30:
        y,x=np.where(L==j)
        cen.append((x.mean(),y.mean(),n))
assert len(cen)>=5,cen
x,y,_=np.array(cen).T; bv,av=np.polyfit(sx*x+ix,sy*y+iy,1)
print("dash centers remeasured:",len(cen))
print("rendered intercept and slope",av,bv,"rendered delta",bv*2.69)
assert abs(bv-2.3)<.1,(av,bv)
