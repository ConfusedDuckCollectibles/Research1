from PIL import Image
import fitz
from statistics import median,mean
import numpy as np
import io
p = fitz.open('paper.pdf')
a = p[6].get_images()[0][0]
A=np.array(Image.open(io.BytesIO(p.extract_image(a)['image'])),dtype=int)
def dark(x,which,cap=145):
 c=A[415:866,x]
 if which=='pre': ok=c.max(axis=1)<45
 else: ok=(c.max(axis=1)-c.min(axis=1)<12)&(c.max(axis=1)<cap)&(c.min(axis=1)>50)
 return median(np.flatnonzero(ok)+415) if ok.any() else np.nan
o={}
for line in open('monthly.txt'):
 t=line.split()
 if t and t[0].isdigit():
  y,m=map(int,t[:2]);o[12*(y-2026)+m-1]=float(t[-1])
cal=[]
for shift in np.arange(-1.5,2.01,.05):
 rows=[]
 for k in range(-26,7):
  x=round(610+161*(k+shift)/12)
  if x<245 or x>=698:continue
  q=mean(o[x] for x in (k-1,k,k+1))
  a=(786-dark(x,'pre'))*5/(786-420)
  rows.append((q-a)**2)
 cal.append((np.sqrt(mean(rows)),shift,len(rows)))
print('best historical month shift',round(float(min(cal)[1]),3),'RMS',round(float(min(cal)[0]),4))
for k in [8,9,10,11,12]:
 for offset in [0,.4,.5]:
  x=round(610+161*(k+offset)/12); y=dark(x,'post')
  print('year/month',2026+k//12,k%12+1,'date shift',offset,'Niño3.4',round((786-y)*5/366,3))
