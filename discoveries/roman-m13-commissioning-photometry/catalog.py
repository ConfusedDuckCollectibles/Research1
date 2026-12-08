from scipy.spatial import cKDTree
import numpy as np,glob,itertools,sys
def load(f):
 z=dict(np.load(f));m=np.isfinite(z['ra'])&np.isfinite(z['dec'])
 z={k:v[m] for k,v in z.items()};z['xy']=np.c_[z['ra']*np.cos(np.deg2rad(36.45)),z['dec']]*3600;z['tree']=cKDTree(z['xy']);z['isol']=z['tree'].query(z['xy'],k=2)[0][:,1]
 return z
