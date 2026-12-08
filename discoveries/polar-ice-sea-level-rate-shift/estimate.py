from common import *
for name in Y:
 y=Y[name];q,sq,eq=fit('q',y);h,sh,eh=fit('h',y);best=min((fit('h',y,k)[1],k)for k in np.arange(1999,2019,.0833333))
 print(name,f'ac {q[2]:.5f} step {h[2]:.4f} best {best[1]:.3f} rms linear / quad / step / free step: {np.std(y-np.c_[np.ones(len(t)),t]@lm(np.c_[np.ones(len(t)),t],y)):.3f} {sq:.3f} {sh:.3f} {best[0]:.3f}')
def boot(f,K=5000):
 rg=np.random.default_rng(941)
 Z=np.c_[[Y[k]for k in M]].T
 n=len(t)
 A=X(t,'h');W=np.linalg.pinv(A);r=Z-A@(W@Z)
 B=X(t,'q');V=np.linalg.pinv(B);s=Z-B@(V@Z)
 # Same resampled blocks for all series; conditional fixed-time uncertainty, no measurement-systematic claim.
 for mode,A0,P,e in [('step',A,W,r),('quad',B,V,s)]:
  pooled=np.empty((K,len(M)))
  b=P@Z
  for j in range(K):
   k=rg.integers(0,n,size=(n+f-1)//f)
   rows=(k[:,None]+np.arange(f)[None,:]).ravel()[:n]%n
   pooled[j]=b[2]+(P@e[rows])[2]
  vals=[pooled[:,2]/pooled[:,0],pooled[:,2]/pooled[:,1]]
  print(mode,'block',f, 'estimates',[(m,round(a,5), np.round(np.quantile(pooled[:,i],[.025,.975]),5).tolist())for i,(m,a) in enumerate(zip(M,b[2]))],'ratio', [np.quantile(v,[.025,.5,.975]).round(4).tolist() for v in vals])
for b in (12,24,48):boot(b)
for k in [2010,2010.5,2011,2011.5,2012,2012.5,2013,2013.5,2014]:
 print('knot',k,[round(fit('h',Y[v],k)[0][2],5)for v in M])
for a,b in [(1993,2024),(1999,2024),(2003,2024),(2005,2024),(1993,2021),(1993,2017)]:
 z=(t>=a)&(t<b)
 print('window',a,b,[round(fit('q',Y[v][z],xt=t[z])[0][2],5) for v in M])
