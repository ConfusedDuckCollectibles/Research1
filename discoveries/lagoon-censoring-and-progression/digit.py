from PIL import Image
import numpy as np

CFG={
 "OS-A":("gr2_lrg.jpg",214.5,2230.5,16.5,917.5,.35,.56),
 "OS-B":("gr2_lrg.jpg",221.5,2237.5,1357.5,2258.5,.35,.56),
 "IRC-A":("plot-000.ppm",152,1241,32,519,.30,.56),
 "IRC-B":("plot-002.ppm",192,1281,25,512,.30,.56),
 "INV-A":("plot-004.ppm",166,1255,26,513,.30,.56),
 "INV-B":("plot-006.ppm",178,1267,28,515,.30,.56),
}
TICKS={"OS-A":(224.5,2220.5,21.5,909.5),"OS-B":(231.,2227.,1363.,2250.5),
 "IRC-A":(158,1236,35,515),"IRC-B":(198,1276,28,508),
 "INV-A":(172,1250,29,509),"INV-B":(184,1262,31,511)}

def trace(key, exp, variant=0):
 f,x0,x1,y1,y0,cutcol,cutrow=CFG[key]
 a=np.asarray(Image.open(f).convert('RGB'),dtype=np.int16)
 xs=np.arange(round(x0)+3,round(x0+(x1-x0)*25/42))
 lo,hi=round(y1)+2,round(y0)-1
 z=a[lo:hi,xs,:]
 ys=np.arange(lo,hi)
 if exp:
  hit=(z[:,:,1]-z[:,:,0]>40+variant*9)&(z[:,:,2]-z[:,:,0]>47+variant*9)
 else:
  hit=(np.ptp(z,axis=2)<max(1,(10 if key.startswith('OS') else 2)+variant*2))&(z.mean(axis=2)>107+variant*8)&(z.mean(axis=2)<155-variant*7)
 # Remove legend and numerical annotation, all lie away from curves here.
 hit[(ys<y1+cutrow*(y0-y1))[:,None]&(xs>x0+cutcol*(x1-x0))[None,:]]=False
 res=np.full(xs.shape,np.nan)
 for j in range(len(xs)):
  ids=np.flatnonzero(hit[:,j])
  if len(ids):
   if 2<j<len(xs)-3:
    ok=hit[:,j-2:j+3].sum(axis=1)
    ii=ids[ok[ids]>=2+int(variant==1)]
    if len(ii):ids=ii
   res[j]=np.median(ys[ids])
 idx=np.isfinite(res)
 res=np.interp(xs,xs[idx],res[idx],left=y1)
 # Short median filter rejects glyph and censor-mark spikes.
 res=np.median(np.lib.stride_tricks.sliding_window_view(np.pad(res,(3,3),mode='edge'),7),axis=1)
 tx0,tx1,top,bot=TICKS[key]
 time=(xs-tx0-(variant*.7))/(tx1-tx0)*42.
 vals=np.clip((bot+variant*.5-res)/(bot-top),0,1)
 keep=time>0
 return np.insert(time[keep],0,0),np.insert(vals[keep],0,1)
def values(key,exp,t,variant=0):
 return np.interp(t,*trace(key,exp,variant))
def survival(key,exp,h,variant=0):
 t=np.linspace(0,h,18001)
 y=values(key,exp,t,variant)
 return np.trapezoid(y,t)
if __name__=='__main__':
 T=np.linspace(0,24,2401)
 for k in CFG:
  for exp in (True,False):
   t,y=trace(k,exp)
   bad=np.max(-np.diff(np.interp(T,t,y))*(-1))
   med=T[np.argmax(np.interp(T,t,y)<=.5)]
   print(k,exp,round(med,3),round(bad,3),*[round(v,3) for v in np.interp(np.arange(0,25,3),t,y)],*[round(survival(k,exp,m),4) for m in [12,18]])
