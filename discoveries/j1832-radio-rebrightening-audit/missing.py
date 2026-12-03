import fitz,numpy as np
import re
p=fitz.open('figures/multi_fit.pdf')[0]
pts=np.genfromtxt('points.csv',delimiter=',',skip_header=1)
L=[32.95000076293945,131.03614807128906,229.122314453125,327.2084655761719]; span=70.06153488; bot=485.08056640625; step=19.37973
geom=[]; paths=p.get_drawings()
for i,d in enumerate(paths):
 if d['color']!=(0.,0.,1.) or len(d['items'])!=1:continue
 _,a,b=d['items'][0]; k=sum(a.x>=s for s in L)-1
 x=(a.x-L[k]-span/2)*378/span
 pi=min((abs((ww[1]+ww[3])*0.5-a.y),int(ww[4][1:])) for ww in p.get_text('words') if re.fullmatch(r'P[0-9][0-9]',ww[4]) and L[k]-31<ww[0]<L[k]-20)[1]
 cand=paths[i-1]
 yr=a.y-(a.y-b.y)*np.exp(-.5)
 coords=[(it[1].x,it[1].y) for it in cand['items']]+[(cand['items'][-1][-1].x,cand['items'][-1][-1].y)]
 σs=[abs((z1[0]+(z2[0]-z1[0])*(yr-z1[1])/(z2[1]-z1[1]))-a.x)*378/span for z1,z2 in zip(coords,coords[1:]) if min(z1[1],z2[1])<yr<max(z1[1],z2[1])]
 geom.append((pi,x,np.mean(σs)))
used=set()
for pi,x,sig in geom:
 ix=np.argmin(abs(pts[:,2]-x)+100*np.isin(np.arange(len(pts)),list(used)))
 diff=abs(pts[ix,2]-x)
 if diff>.01:print('UNASSIGNED',pi,x,sig)
 else: used.add(ix)
assert len(used)==209 and len(geom)==210; print('N assigned',len(used),'N all',len(geom))
# Reconstruct exact original weighting and explore inverse model.
u=[(pi,x,s) for pi,x,s in geom if not np.any(abs(pts[:,2]-x)<.03)]
assert len(u)==1
pi,x,sig=u[0]
w=[(a,b,c) for a,b,c in geom if a==pi and abs(b-x)>.03]
g,t,y,h=pts.T
nearest=[np.argmin(abs(y-b)) for a,b,c in w]
tm=np.mean([t[i]+(x-y[i])/86400 for i in nearest])
q=(t-(min(t)+max(t))*.5)*86400
X=np.concatenate((q[:,None],np.eye(8)[g.astype(int)]),axis=1)
Y=y.copy(); sigmas=h.copy()
from scipy.optimize import curve_fit
def solve(X,Y,sigmas):
 ps,pc=curve_fit(lambda m,*b:m@b,X,Y,sigma=sigmas,p0=np.zeros(9))
 return (ps[0], np.sqrt(pc[0,0]),2656.254*(1+ps[0]))
print('fit assigned',solve(X,Y,sigmas))
print('unassigned date and width',tm,sig)
A=solve(np.r_[X,np.array([[(tm-(min(t)+max(t))*.5)*86400]+[0]*8])],np.r_[Y,x],np.r_[sigmas,sig])
print('fit unassigned implicit zero intercept',A)
for pi in [0,4,6,14,15,24,25,35,36,79,86]:
 cs=[(x,np.argmin(abs(y-x))) for ix,x,w in geom if ix==pi and np.min(abs(y-x))<.01]
 print(pi,cs, [t[j] for x,j in cs])
