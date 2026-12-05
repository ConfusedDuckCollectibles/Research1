from PIL import Image
import numpy as np
import sys,io,fitz
from scipy.ndimage import gaussian_filter1d
from pathlib import Path
# Native Fig 3 RGB raster extracted directly from published-author preprint PDF.
doc=fitz.open(sys.argv[1])
images=doc[4].get_images()
field=[g for g in images if g[2:4]==(2000,1392)]
assert len(field)==1,"Expected publisher-format Figure 3 (page five)"
A=np.asarray(Image.open(io.BytesIO(doc.extract_image(field[0][0])["image"])).convert("RGB").resize((3000,2100)))
# axis centers, in native raster pixels. y=30 is 25.5, y=1151.5 is 28.5;
# x=1645.8 is 0, x=2252.4 is 300.
y0,y1=19.5,1158; x0,x1=1648.5,2260.5
def magn(y):return 25.5+(y-y0)*3/(y1-y0)
def cnt(x):return (x-x0)*300/(x1-x0)
r,g,b=A.transpose(2,0,1)
color=(r<30)&(g>45)&(g<100)&(b>35)&(b<95)&(g>b+4)&(b>r+12)
args=[]
for y in range(820,1090):
 z=np.where(color[y,1649:2261])[0]+1649
 if len(z):args.append((y,magn(y),cnt(np.median(z)),len(z)))
arr=np.array(args)
# Tight near peak and its neighboring local valleys; values robust to pixels:
for yy in [899,902,926,928,930,940,952,954,960,980,984,990]:
 ix=np.argmin(abs(arr[:,0]-yy));print('trace',*arr[ix])
def maxsigma(t):
 a,b,c=t
 lam=(b[1]-a[1])/(c[1]-a[1])
 l=np.log(b[2])-(1-lam)*np.log(a[2])-lam*np.log(c[2])
 co=(b[1]-a[1])*(c[1]-b[1])/2
 return l,co,np.sqrt(co/l) if l>0 else float('inf')
# Exhaustive y-position/readout perturbations +/-2px vertically and 3px horizontally,
# also +/-1.5px x-axis zero and +/-3px span; select the worst upper bound.
from itertools import product
for centers in [(901,931,958),(914,932,958),(932,984,1012)]:
  points=[arr[np.argmin(abs(arr[:,0]-yy))] for yy in centers]
  v=maxsigma(points); print('triplet',centers,[tuple(z[:3]) for z in points],v)
  worst=0
  for dy in product(range(-2,3),repeat=3):
   base=[arr[np.argmin(abs(arr[:,0]-(j+k)))] for j,k in zip(centers,dy)]
   for magScale in [3/1142,3/1135]:
    for X in [-1.5,1.5]:
     f=[]
     for i,row in enumerate(base):
      u=row.copy(); u[1]=25.5+(u[0]-y0)*magScale
      u[2]+=((-3 if i==1 else 3)+X)*300/(x1-x0);f.append(u)
     val=maxsigma(f)[2]; worst=max(worst,val)
  print('worst smoothing sigma for triplet',worst)
  assert worst<.4


# Independent test on the released star catalog rather than the plotted trace's curvature.
m,c=np.loadtxt(sys.argv[2],skiprows=1).T
q=m-28+2.3*c
M=m[(q>2)&(q<3.2)]
assert len(m)==10438 and len(M)==5375
points=arr[::3,1]; plotted=arr[::3,2]
for sigma in (.028,.4):
  runs=[]
  for bw in (.068,.070,.071,.072,.074,.075):
    for phase in np.arange(25.43,25.5,.001):
      edges=np.arange(phase,29.3,bw)
      n=np.histogram(M,edges)[0].astype(float)
      pred=np.interp(points,(edges[1:]+edges[:-1])/2,gaussian_filter1d(n,sigma/bw))
      a,b=np.linalg.lstsq(np.c_[pred,np.ones(len(pred))],plotted,rcond=None)[0]
      runs.append((float(np.sqrt(np.mean((a*pred+b-plotted)**2))),float(bw),float(phase),float(a),float(b)))
  print("Histogram-fit RMS, bin size, phase, scale, offset at",sigma,":",min(runs))
  assert (min(runs)[0]<3 if sigma<.1 else min(runs)[0]>10)
