from PIL import Image
import numpy as np
from contrast_extra import summarize
a=np.asarray(Image.open('visits.png').convert('RGB'),dtype=int)
r,g,b=a.transpose(2,0,1)
M=(r>120)&(r<209)&(g<132)&(r-g>40)&(g-b>5)
x,q=np.load('tpl.npz')['2'].T
R=[]
for j in range(5):
 out=[]
 for w in np.r_[np.arange(2.89,3.70,.04),np.arange(3.85,5.14,.04)]:
  xx=round(632+(w-3)*1308)
  yl,yh=(115+513*j,592+513*j) if j<4 else (2150,2648)
  if j==0 and xx>1790: yl=max(yl,235)
  W=M[yl:yh,xx-23:xx+24]
  mom=W.sum(axis=1)
  peak=np.flatnonzero(mom>=max(mom.max()-4,14))
  if not len(peak): raise ValueError((j,w,mom.max()))
  c=yl+np.mean(peak)
  k=W[:,19:28].sum(axis=1); sel=np.flatnonzero(k>=5)+yl
  # Use error-bar rows of sufficient width, independently read upper/lower radii.
  far=sel[abs(sel-c)<190]
  L=c-far[0]; U=far[-1]-c
  if abs(L-U)>9: print('trunc/overlap',j,'%.2f'%w, int(L),int(U))
  s=max(L,U)-2
  s*= 100/(293.5 if j==4 else 96.75)
  d=(2238-c)*100/293.5+700 if j==4 else (167+513*j-c)*100/96.75+800
  out.append([w,d,s])
 W=np.array(out)
 np.savetxt(f'fig_Eureka_{j}.csv',W, delimiter=',',header='lambda_um,depth_ppm,err_ppm')
 w,y,s=W.T
 z=np.trapezoid(np.interp(w[:,None]+np.linspace(-.02,.02,501),x,q),dx=1/500,axis=1)
 weight=1/s**2
 for group in (w<3.8,w>3.8):
  z[group]-=np.average(z[group],weights=weight[group]); y[group]-=np.average(y[group],weights=weight[group])
 k=(z*z*weight).sum(); h=(z*y*weight).sum()
 R.append((h/k,1/k**.5,h/k**.5))
 print('FIG',j+1,np.round(R[-1],4))
p=np.array(R)
print('Pooled fig',summarize(p[:4,0],p[:4,1]), 'leave2', summarize(p[[0,2,3],0],p[[0,2,3],1]))
