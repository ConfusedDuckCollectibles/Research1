import numpy as np
from scipy.spatial import cKDTree
def read(path):
 return np.genfromtxt(path,delimiter=",",names=True,dtype=float,encoding="utf-8")
x=read('gaia-esa.csv')
G=x['phot_g_mean_mag']; col=x['bp_rp']
def xy(x,c=(260.0684,57.9185)):
 return np.c_[(x['ra']-c[0])*np.cos(np.radians(c[1]))*60,(x['dec']-c[1])*60]
rad=np.linalg.norm(xy(x),axis=1)
ra,dec=x['pmra'],x['pmdec'];er=x['pmra_error'];ed=x['pmdec_error'];corr=x['pmra_pmdec_corr']
u=(ra-.042)/np.hypot(er,.028)
v=(dec+.188)/np.hypot(ed,.028)
z=(u*u-2*corr*u*v+v*v)/(1-corr*corr)
pr=np.abs(x['parallax']+.017)<3*x['parallax_error']
def load_spec(name):
 y=read(name)
 # Broad Doppler-velocity band centered on Draco's ~-292 km/s.
 # Use raw heliocentric velocity, before systemic subtraction, verified below.
 ok=np.isfinite(y['vraw'])&(abs(y['vraw']+292)<35)
 print(name,'all',len(y),'spectra',np.isfinite(y['vraw']).sum(),'member-velocity cut',ok.sum(),'median vraw and LOS',np.nanmedian(y['vraw']),np.nanmedian(y['vlos']))
 d,m=cKDTree(xy(x)).query(xy(y[ok]));print('matched',sum(d<.5/60))
 return m[d<.5/60]
m1=load_spec('draco_G26_dataset.csv');m2=load_spec('draco_W23_dataset.csv')
u0=np.union1d(m1,m2); print('union spectroscopic',len(u0))
print('spec CMD')
for ml,mh in zip(np.arange(15,21,.5),np.arange(15.5,21.5,.5)):
 q=(G[u0]>=ml)&(G[u0]<mh)&np.isfinite(col[u0])
 if q.sum(): print(ml,q.sum(),np.round(np.quantile(col[u0][q],[.01,.1,.5,.9,.99]),3))
edges=[0,2,3,4,5,6,8,10,12,15,20,30,40]
for tag,ix in [('spec',np.isin(np.arange(len(G)),u0)),
               ('astrometry',pr&(z<6)&(x['ruwe']<1.4)),
               ('all DR3',np.ones(len(G),bool))]:
 print(tag, np.histogram(rad[ix],edges)[0])
