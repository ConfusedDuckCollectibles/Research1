from PIL import Image
import numpy as np
from pathlib import Path
import sys
p=np.asarray(Image.open(sys.argv[1] if len(sys.argv)>1 else 'f10.png').convert('RGB'))
s=p.shape[1]/1205
# Calibrate using the publication's visible horizontal 1200/0 panel b ticks
# and its bar-panel 1200/0 ticks. Coordinates refer to a 1205-wide preview.
def window(x0,y0,x1,y1):
 return p[round(s*y0):round(s*y1)+1,round(s*x0):round(s*x1)+1]
def axis(y):
 a=window(111,y-3,1187,y+3)
 black=(a[:,:,0]<=45)&(a[:,:,1]<=45)&(a[:,:,2]<=45)
 return round(s*(y-3))+np.argmax(black.sum(1))
top,bott=axis(396),axis(752)
bt,bb=axis(38),axis(395)
print('axis rows',top,bott,bt,bb)
for i,y in zip(range(7,15),[629,545,493,438,428,474,542,623]):
 x=113.7+(1184.9-113.7)*(i-1)/19
 a=window(x-1,y-14,x+1,y+14)
 grey=(a==128).all(axis=2)
 rows=np.flatnonzero(grey.sum(axis=1))
 assert len(rows)>10
 cy=round(s*(y-14))+np.median(rows)
 peak=1200*(bott-cy)/(bott-top)
 b=window(x-1,44,x+1,393)
 # The colored stack starts just below a thin black border.
 chroma=(b.max(2).astype(int)-b.min(2)>30)
 iy=np.flatnonzero(chroma.sum(1)>0)[0]+round(s*44)
 hp=1200*(bb-iy)/(bb-bt)
 print(i,round(peak,2),round(hp,2),round(hp-peak,2))
