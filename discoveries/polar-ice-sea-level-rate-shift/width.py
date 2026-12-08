from common import *
g=np.random.default_rng(613)
n=len(t);K=np.arange(2007,2016.01,1/12)
A=np.c_[np.ones(n),t];R=np.linalg.qr(A)[0]
Ws=[0,.25,.5,1,2]
def vector(k,w):
 x=t-k;a=np.maximum(0,x)if w==0 else w*np.logaddexp(0,x/w)
 b=a-R@(R.T@a);return b/np.linalg.norm(b)
H={w:np.stack([vector(k,w)for k in K]) for w in Ws}
for k in ['CU','NOAA','CU_res','NOAA_res']:
 y=Y[k]; z=y-R@(R.T@y)
 for w in Ws[1:]:
  u=np.argmax((H[w]@z)**2); linear=R@(R.T@y);f=linear+H[w][u]*(H[w][u]@z);e=y-f
  obs=max((H[0]@z)**2)-max((H[w]@z)**2)
  rs=[]
  for bl in (12,24,48):
   rows=(g.integers(n,size=(2600,(n+bl-1)//bl,1))+np.arange(bl)).reshape(2600,-1)[:,:n]%n
   xx=f+e[rows];s0=np.max((xx@H[0].T)**2,axis=1);s1=np.max((xx@H[w].T)**2,axis=1)
   rs.append((1+np.sum(s0-s1>=obs+1e-10))/(len(xx)+1))
  print(k,round(w*2*np.log(9),3),round(obs,4),np.round(rs,4).tolist())
