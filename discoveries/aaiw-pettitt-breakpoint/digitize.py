"""Digitize thick smoothed lines in published supplementary figures, not raw data."""
import numpy as np
from scipy.stats import rankdata
from PIL import Image
from pathlib import Path
from datetime import date
from argparse import ArgumentParser
a=ArgumentParser()
a.add_argument('--variant',type=int,default=0)
a.add_argument('--save',type=str,default='')
opt=a.parse_args()
for ind,n in enumerate((15,16)):
 rgb=np.array(Image.open(f'p{n}-000.jpg'),dtype=np.int16)
 sc=rgb.shape[1]/1350
 if n==15:
  xx=np.linspace(157.8,1256.7,360)
  names=['ice']
 else:
  xx=np.linspace(197.1,1219.4,240)
  names=['EN4','IAP','RG-ARGO']
 xb,xe=xx[[0,-1]]
 pix=rgb[int(41*sc):int(234*sc),int(xb*sc):int(xe*sc)+1]
 yy=(np.arange(pix.shape[0])+int(41*sc))/sc
 red,green,blue=pix.transpose(2,0,1)
 masks=[1-np.max(pix,axis=2)/255]
 if n==16:
  masks += [(blue-(red+green)/2)/150, ((red-green)*0.75+(red-blue)*0.25)/120]
 for k,nm in enumerate(names):
  scr=np.array(masks[k],dtype=float)
  if n==15:
   Y=np.where(yy[:,None]>166, np.arange(scr.shape[1])[None,:]/sc+xb<300,False)
   scr[Y]=0
  elif n==16:
   # The top-right legend is above the data at those dates.
   Y=np.where(yy[:,None]<106, np.arange(scr.shape[1])[None,:]/sc+xb>960,False)
   scr[Y]=0
  if k==0:
   scr[scr<(.77 if opt.variant%2==0 else .65)]=0
  else:
   scr[scr<(.37 if opt.variant%2==0 else .46)]=0
   if k==1:scr[blue<120]=0
   if k==2:scr[(red<165)|(green<85)]=0
  if n==16:
   # Remove horizontal dotted epoch means and the vertical breakpoint lines.
   # A real curve can locally cross a removed row.
   rows=(scr>0).mean(axis=1)
   bands=rows>(.165 if opt.variant<2 else .22)
   scr[bands,:]=0
   cols=(scr>0).mean(axis=0)
   scr[:,cols>.13]=0
  else:
   if k==0:scr[(red-green>20)|(blue-red>20)]=0
  out=np.full(len(xx),np.nan)
  yyall=[]
  for i,cx in enumerate(xx):
   mid=int(sc*(cx-xb))+((opt.variant//2)%3-1)*3
   t=np.maximum(0,mid-3);u=np.minimum(scr.shape[1],mid+4)
   p=np.sum(scr[:,t:u],axis=1)
   sel=np.flatnonzero(p>.48 if opt.variant%2==0 else p>.64)
   cs=[]
   for g in np.split(sel,np.flatnonzero(np.diff(sel)>2)+1):
    if g.size:
     cs.append((float(np.average(yy[g],weights=p[g])),float(p[g].sum())))
   yyall.append(cs)
  # Choose a continuous path from supported line centres, never from a blank.
  good=[i for i,c in enumerate(yyall) if c]
  st=good[0]
  def cost_from(ref,past,j,v):
   d=abs(v-ref)/(j-past)**.55
   return .35*d+.028*d*d
  costs=np.array([-np.log1p(v[1]) for v in yyall[st]])
  mem=[]
  for j0,j in zip(good,good[1:]):
   C=[np.array([cost_from(u[0],j0,j,v[0])-np.log1p(v[1]) for u in yyall[j0]])+costs for v in yyall[j]]
   ix=np.array([c.argmin() for c in C])
   costs=np.array([c[u] for c,u in zip(C,ix)])
   mem.append(ix)
  j=costs.argmin()
  out[good[-1]]=yyall[good[-1]][j][0]
  for i,ix in zip(good[-2::-1],mem[::-1]):
   j=ix[j]
   out[i]=yyall[i][j][0]
  v=-np.interp(np.arange(len(xx)),good,out[good])
  du=np.sign(v[:,None]-v[None,:]).sum(axis=1)
  U=np.cumsum(du)
  r=rankdata(v); assert np.allclose(U,2*np.cumsum(r)-(len(r)+1)*np.arange(1,len(r)+1))
  t=np.argmax(np.abs(U))
  M=np.cumsum([np.sign(v[i]-v[:i]).sum() for i in range(len(v))])
  j=np.argmax(np.abs(M))
  dM=np.gradient(M);turn=np.flatnonzero((dM[:-1]>0)&(dM[1:]<=0))
  fmt=lambda i:f'{(1994 if n==15 else 2004)+i//12:04}-{i%12+1:02}'
  h=max(turn,key=lambda k:abs(M[k])) if len(turn) else 0
  print(nm,'missing',len(v)-len(good),'actual Pettitt',fmt(t),U[t], 'wrong abs',fmt(j),M[j],'wrong min',fmt(M.argmin()),M.min(),'wrong local max',fmt(h),M[h], 'end',M[-1])
  if opt.save:np.savetxt(opt.save+'-'+nm+'.csv',np.column_stack((xx, v, U, M)),delimiter=',',header='x,negative_y,U,upairprefix')
