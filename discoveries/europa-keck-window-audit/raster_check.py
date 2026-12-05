#!/usr/bin/env python3
"""Independent visual geometry using the Poppler-rendered supplement at 576 dpi."""
from PIL import Image
import numpy as np
import sys
A=np.asarray(Image.open(sys.argv[1]).convert("RGB"))
# Bounds in PDF points for the central peak of panel six.
s=8
x0,x1,y0,y1=267,284,372,377
R=A[y0*s:y1*s,x0*s:x1*s].astype(int)
mask=((R[:,:,2]-R[:,:,0]>65)&(R[:,:,1]-R[:,:,0]>30))
ys,xs=np.nonzero(mask)
assert ys.size>0
x=x0+np.median(xs[ys<=ys.min()+4])/s
# Tick values manually read at 3399.0 and 3399.5; tick center x positions
# measured in this raster independently of the vector fit.
line=3399.+(x-261.625)*(.5/(286.625-261.625))
print("Poppler raster blue peak",line)
assert 3399.25<line<3399.30
