import csv
import itertools
import numpy as np
from scipy.optimize import differential_evolution, least_squares
p=list(csv.DictReader(open('orbits.csv')))[0]
assert p['source_id']=='5853498713190525696'
sp=np.array([[57406,.08,870,3.7],[57830,100.82,809,1.2],[58222,157.13,1104,2.2],[58227,158.19,1068,3.4],[58244,159.36,1092,5.9],[58257,160.83,1087,1.2],[58288,164.47,1079,4.1],[58588,218.67,802,1.6],[58621,225.13,767,3.1]])
julian=lambda a:(np.asarray(a)-2000)*365.25+51544.5
t0=float(p['T0'])
plx=float(p['parallax'])/1000
means=np.array([float(p[x]) for x in ('P_day','a2_au','i','OMEGA','omega')])
errs=np.array([float(p[x]) for x in ('P_day_error','a2_au_error','i_error','OMEGA_error','omega_error')])
obs=sp[:,2,None]/1000*np.c_[np.sin(np.deg2rad(sp[:,1])),np.cos(np.deg2rad(sp[:,1]))]
def predict(t,params,reflex=True):
    P,a,i,O,w=params
    i,O,w=np.deg2rad([i,O,w]);phase=w+2*np.pi*(np.asarray(t)-julian(t0))/P
    x=np.cos(phase)
    y=np.sin(phase)*np.cos(i)
    uv=np.array([np.sin(O)*x+np.cos(O)*y,np.cos(O)*x-np.sin(O)*y]).T
    return (-1 if reflex else 1)*plx*a*uv
assert np.linalg.norm(predict(julian(2017.5),means)-[-.3487,-.1780])<.001
assert np.linalg.norm(predict(julian(2027.5),means)-[.1161,-1.1884])<.002
for row,va,ob in zip(sp,predict(sp[:,0],means),obs):
    print(int(row[0]), 'observed E,N', np.round(ob,4),'Gaia E,N',np.round(va,4),
          'difference',round(np.linalg.norm(ob-va),4),'without sign',round(np.linalg.norm(ob+va),4))
idx=sp[:,0]==58244; tt=float(sp[idx,0][0]); oo=obs[idx][0]
for s in (1,2,3):
    bounds=list(zip(means-s*errs,means+s*errs))
    nm=differential_evolution(lambda z: predict(tt,z)[1],bounds,seed=434,tol=1e-10)
    d=differential_evolution(lambda z: np.linalg.norm(predict(tt,z)-oo),bounds,seed=542,tol=1e-10)
    print('rectangular sensitivity scale',s,'minimum north',nm.fun,'minimum distance',d.fun,'closest E,N',predict(tt,d.x),'params',d.x)
# Fit old positions independently under the Gaia conventional coordinate system.
# All first-epoch detections are tentative; these are conditional shape fits only.
W=sp[:,3,None]/.04
mask=sp[:,0]!=57830
for name,g in [('same sign',True),('opposite',False)]:
 x=means.copy()
 def residual(z):return ((predict(sp[mask,0],z,reflex=g)-obs[mask])*W[mask]).ravel()
 best=None
 for ph, O in itertools.product(range(0,360,45),range(0,360,90)):
    x[-2:]=[O,ph]
    L=least_squares(residual,x,bounds=([1000,.5,0,-720,-720],[3200,3,180,720,720]),max_nfev=500)
    if best is None or L.cost<best.cost:best=L
 print(name,'old imaging-only circular fit std convention',best.x,'objective',2*best.cost)
