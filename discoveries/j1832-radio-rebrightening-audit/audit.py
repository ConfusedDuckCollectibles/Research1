import numpy as np, fitz,json
from collections import Counter
p=fitz.open('period.pdf')[0]
C=['1f77b4','ff7f0e','2ca02c','d62728','9467bd','8c564b','e377c2','7f7f7f']; colors=[tuple(int(x[i:i+2],16)/255 for i in (0,2,4)) for x in C]
pts=[]; marks=[]
for d in p.get_drawings():
 c=d['color']; it=d['items']
 if c is None:continue
 k=np.argmin([sum((a-b)**2 for a,b in zip(c,k)) for k in colors])
 if max(abs(a-b) for a,b in zip(c,colors[k]))>.015:continue
 if d['type']=='fs' and len(it)==8 and abs((d['rect'].x0+d['rect'].x1)/2-348.005)>0.02: marks.append((k,d['rect'].tl+(d['rect'].br-d['rect'].tl)*.5))
 if d['type']!='s' or len(it)!=1 or it[0][0]!='l':continue
 _,l,r=it[0]
 if abs(l.y-r.y)>1e-4 or abs((l.x+r.x)/2-348.005)<0.02: continue
 x=((l.x+r.x)/2-235.25035095214844)*50/61.1516304
 t=60600+(153.3797607421875-l.y)*100/34.134467
 w=(r.x-l.x)*25/61.1516304
 if w>0:pts.append((k,t,x,w,(l.x+r.x)/2,l.y))
print('counts',Counter(x[0] for x in pts),len(marks),'bad match',max(min(abs(a-.5*(l+r)) if False else abs(a-xx)+abs(b-yy) for kk,pp,ss,ww,xx,yy in pts if kk==k) for k,(a,b) in marks))
q=np.array(pts); g=q[:,0].astype(int); tj=q[:,1]; t=(tj-60615)/365.25; y=q[:,2]; err=q[:,3]
epoch=np.floor(tj).astype(int)
# Merge nearby day boundaries if they were one observing window.
def session(thresh):
 idx=np.argsort(tj); cl=np.zeros(len(tj),int); cl[idx]=np.r_[0,np.cumsum(np.diff(tj[idx])>thresh)]
 return cl
def fit(t,y,g,err,cl=None):
 X=np.c_[t,np.eye(8)[g]]; W=1/err**2
 V=np.linalg.pinv(X.T@(W[:,None]*X)); b=V@(X.T@(W*y)); r=y-X@b; n,lenb=len(y),np.linalg.matrix_rank(X)
 out={'slope_day':b[0]/365.25,'period':2656.254*(1+b[0]/(365.25*86400)),'slope_formal':np.sqrt(V[0,0]*sum(W*r**2)/(n-lenb))/365.25,'rms':np.sqrt(np.mean(r*r)),'rank':lenb,'chi':sum(W*r**2)}
 if cl is not None:
  ss=np.array([X[cl==k].T@(W[cl==k]*r[cl==k]) for k in sorted(set(cl))])
  nc=len(ss); VC=V@(ss.T@ss)@V*nc/(nc-1)*(n-1)/(n-lenb)
  out['slope_cluster']=np.sqrt(VC[0,0])/365.25
 return out
print('vector',fit(t,y,g,err))
# Verify estimate by independently profile-fitting one common slope after exact weighted centering by component.
t0=np.zeros(len(t)); y0=np.zeros(len(t)); W=1/err**2
for comp in range(8):
 idx=g==comp; t0[idx]=t[idx]-np.average(t[idx],weights=W[idx]);y0[idx]=y[idx]-np.average(y[idx],weights=W[idx])
m=np.dot(t0*W,y0)/np.dot(t0*W,t0); assert abs(m/365.25-fit(t,y,g,err)['slope_day'])<1e-10
rs=[]
for th in [.05,.15,.5,1.5,5]:
 cl=session(th); uc=np.unique(cl); data=[]
 for k in uc:
  mask=cl!=k
  data.append([float(min(tj[~mask])),int(sum(~mask)),fit(t[mask],y[mask],g[mask],err[mask])['period']])
 rs.append((th,fit(t,y,g,err,cl),data))
 print('cluster',th,len(uc),fit(t,y,g,err,cl),'jackknife period',min(x[2] for x in data),max(x[2] for x in data)); 
 if th in [.5,5]:print('sessions',data)
print('unit',fit(t,y,g,np.ones_like(err),session(.5)))
for st in [3,10,20,30]:print('floor',st,fit(t,y,g,np.sqrt(err**2+st**2),session(.5)))
# Fit unrestricted observing-session intercepts; any remaining period leverage is within sessions (cross-session clock not identified).
for th in [.15,.5]:
 c=session(th); X=np.c_[t,np.eye(8)[g],np.eye(max(c)+1)[c]]; W=1/err**2
 V=np.linalg.pinv(X.T@(W[:,None]*X)); b=V@(X.T@(W*y)); r=y-X@b; print('unrestricted sessions',th,b[0]/365.25,np.sqrt(V[0,0]*(W*r*r).sum()/(len(y)-np.linalg.matrix_rank(X)))/365.25)
np.savetxt('points.csv',q[:,:4],delimiter=',',header='component,MJD,centroid_s,component_width_s',comments='')
# Read the fitted line slopes themselves separately from marker and error-bar coordinates.
for f in p.get_drawings():
 if f['type']=='s' and len(f['items'])>2 and f['color'] is not None:
  it=f['items']; a=it[0][1]; z=it[-1][-1];
  if z.y>=a.y-0.1:continue
  print("drawn line slope (s/day)",(z.x-a.x)*50/61.1516304/((a.y-z.y)*100/34.134467),f['color'])
