from PIL import Image
import numpy as np
pairs=[(6,[(136.6,419.6,170.8),(810.3,1092.8,171.7)]),(8,[(136.7,419.6,171.1),(810.2,1092.7,171.1)]),(10,[(137.1,419.6,171.6),(810,1092.8,171.1)])]
for page, charts in pairs:
 A=np.array(Image.open(f'loo-{page:02d}.png').convert('RGB'))
 for panel,(a,b,c) in enumerate(charts):
  R=[]
  for m in (12,18,24):
   xx=round(2*(a+(b-a)*m/24))
   # Graphic fills are in near-neutral components though text is darker.
   z=A[360:850,xx-10:xx+11,:].astype(int)
   valid=(abs(z[:,:,0]-120)<=4)&(abs(z[:,:,1]-119)<=4)&(abs(z[:,:,2]-124)<=4)
   y=np.where(valid.sum(axis=1)>=12)[0]+360
   if not len(y):raise ValueError((page,xx))
   # count repeated rows, choose strongest cluster to reject annotations.
   vals,cts=np.unique(y,return_counts=True)
   yy=np.median(y[y<=y.min()+3])/2
   R.append(round(1-(yy-c)/297.4,5))
  print(page,panel,R)
