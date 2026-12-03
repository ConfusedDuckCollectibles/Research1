"""Conditional integration of the displayed Fig 4a, not a new glacier projection."""
import numpy as np, openpyxl, re
from scipy.interpolate import RegularGridInterpolator
from PIL import Image
W=openpyxl.load_workbook('3_ESM.xlsx',read_only=True,data_only=True)
E=np.array([list(map(float,re.findall(r'[0-9.]+',x[0])))[-7:] for x in W['Sheet5'].values if isinstance(x[0],str) and re.match(r'^\d+ m yr',x[0])])
assert E.shape==(15,7)
interp=RegularGridInterpolator((np.arange(10,151,10),np.arange(7)),E)
P=np.array([(8,46,85),(64,53,158),(117,74,146),(167,92,135),(217,109,106),(248,145,66),(248,198,65),(247,208,69)])
def replay(f,spatial_shift=(0,0),bin_slack=0,step=1):
 A=np.asarray(Image.open(f).convert("RGB")).astype(float)
 sy,sx=A.shape[0]/284,A.shape[1]/685
 yy,xx=np.mgrid[round(7*sy):round(243*sy):step,round(36*sx):round(234*sx):step]
 x=xx/sx;y=yy/sy
 m=60+(x-54)*.50+spatial_shift[0];l=(243-y)/36.55+spatial_shift[1]
 good=(m>=50)&(m<=150)&(l>=0)&(l<=6)
 obscure=((x<=103)&(y>=131)&(y<=217))|((x<=53)&(y>=221))
 # Stop where labelled inset/axis pixels intrude. We show how much high-output mass necessary if excluded elsewhere.
 V=A[yy[good&~obscure],xx[good&~obscure]]
 dist=((V[:,None,:]-P[None,:,:])**2).sum(2)
 assert np.median(dist.min(1))<16
 i=(dist.min(1)<45**2)
 m=m[good&~obscure][i]; l=l[good&~obscure][i]
 Y=interp(np.c_[m,l]); k=dist.argmin(1)[i]
 lo=np.maximum(0,k-bin_slack);hi=k+1+bin_slack
 def bound(high):
  a,b=0.,60.
  for _ in range(60):
   t=(a+b)/2
   if ((Y-t)*np.where((Y>t)==high,hi,lo)).sum()>0:a=t
   else:b=t
  return (a+b)/2
 w=(lo+hi)*.5; highY=Y>=30; mean=np.average(Y,weights=w)
 max_tail=hi[highY].sum()/(hi[highY].sum()+lo[~highY].sum())
 highmean=Y[k==k.max()].mean()
 peaks=[np.quantile(z,[.05,.95]).tolist() for z in [m[k==k.max()],l[k==k.max()],Y[k==k.max()]]]
 return {'N':len(Y),'mean_mm':mean,'mean_range_mm':[bound(False),bound(True)],'sdev_mm':np.sqrt(np.average((Y-mean)**2,weights=w)),'tail_center':float(w[highY].sum()/w.sum()),'tail_max':float(max_tail),'top_bin_mean_mm':float(highmean),'top_bin_melt_length_and_SLE_90_ranges':peaks,'unseen_55mm_mass_to_raise_max_to_30':(30-bound(True))/(55.4-bound(True))}
if __name__=='__main__':
 print('figure direct replay')
 for f in ['fig4small.png','fig4.png']:
  print(f,replay(f,step=2 if f=='fig4.png' else 1))
 stress=[]
 for dx in [-.75,0,.75]:
  for dy in [-.075,0,.075]:
   stress.append(replay('fig4.png',(dx,dy),bin_slack=.5,step=3))
 print('all shifted wider-bin stress cases',max(x['mean_range_mm'][1] for x in stress),max(x['tail_max'] for x in stress),min(x['mean_range_mm'][0] for x in stress))
