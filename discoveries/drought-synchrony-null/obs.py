import numpy as np
from osgeo import gdal,ogr
from scipy.stats import hypergeom
from pathlib import Path
import datetime, calendar
gdal.UseExceptions()
def grids(path,field=None):
 ds=ogr.Open(path);l=ds.GetLayer()
 r=gdal.GetDriverByName('MEM').Create('',144,72,1,gdal.GDT_Byte)
 r.SetGeoTransform((-180,2.5,0,90,0,-2.5));r.SetProjection(l.GetSpatialRef().ExportToWkt())
 if field is None:
  gdal.RasterizeLayer(r,[1],l,burn_values=[1]);return r.ReadAsArray()
 mask={}
 for f in l:
  n=f.GetField('Acronym')
  if f.GetField('Type')=='Ocean' or n in ('EAN','WAN'):continue
  mask[n]=f.GetFID()
 out={}
 for n,i in mask.items():
  l.SetAttributeFilter(f'FID={i}')
  r.GetRasterBand(1).Fill(0)
  gdal.RasterizeLayer(r,[1],l,burn_values=[1])
  out[n]=r.ReadAsArray().astype(bool)
 return out
g=gdal.OpenEx('gpcp.nc',gdal.OF_MULTIDIM_RASTER).GetRootGroup()
date=[datetime.date(1800,1,1)+datetime.timedelta(days=int(i)) for i in g.OpenMDArray('time').ReadAsArray()]
p=g.OpenMDArray('precip').ReadAsArray()
p=np.roll(p,72,axis=2)
assert p.shape[1:]==(72,144) and np.all(p>=0)
p=p*np.array([calendar.monthrange(d.year,d.month)[1] for d in date])[:,None,None]
p=np.lib.stride_tricks.sliding_window_view(p,12,axis=0).sum(-1)
date=date[11:]
i=np.array([i for i,d in enumerate(date) if 1982<=d.year<=2023])
p=p[i];c=np.array([date[i].month for i in i]); years=np.array([date[i].year for i in i]); assert len(p)==504
land=grids('land/ne_110m_land.shp')
polys=grids('rx/IPCC-WGI-reference-regions-v4.shp','Acronym')
weight=np.cos(np.deg2rad(np.linspace(88.75,-88.75,72)))[:,None]
names=sorted(polys)
def network(x):
 N,J=x.shape; assert N<=504
 a=x.astype('int32')
 n=a.sum(0); o=a.T@a
 q=hypergeom.ppf(.99,N,n[:,None],n[None,:])
 d=(o>q)&(o*N>n[:,None]*n[None,:])
 np.fill_diagonal(d,False)
 f=np.fft.rfft(a,axis=0)
 cc=np.rint(np.fft.irfft(f[:,:,None]*f[:,None,:].conj(),n=N,axis=0))
 assert np.array_equal(cc[0],o)
 for i,j in list(zip(*np.where(np.triu((cc>=o[None]).mean(0)<=.02,1))))+[ (0,1), (2,3) ]:
  direct=np.array([a[:,i]@np.roll(a[:,j],k) for k in range(N)])
  assert np.array_equal(direct,cc[:,i,j])
 annual=((cc[::12]>=o[None]).mean(0)<=.05)&(o*N>n[:,None]*n[None,:])
 np.fill_diagonal(annual,False)
 if N==504:
  pp=((cc>=o[None]).mean(0)<=.05)&(o*N>n[:,None]*n[None,:]);np.fill_diagonal(pp,False)
  print('season-aligned shifts vs all shifts, alpha .05',annual.sum()//2,pp.sum()//2,flush=True)
 ps=(cc>=o[None]).mean(0)
 s=(ps<=.01)&(o*N>n[:,None]*n[None,:]);np.fill_diagonal(s,False)
 return d,s
def band(a,mode,threshold):
 score=np.empty_like(p)
 for mon in range(1,13):
  m=c==mon
  if mode=='z':
   center=p[m].mean(0);std=p[m].std(0)
   score[m]=(p[m]-center)/np.where(std>0,std,np.inf)
  else:
   from scipy.stats import rankdata,norm
   rat=(rankdata(p[m],axis=0)-.5)/sum(m)
   score[m]=norm.ppf(rat)
 pp=np.array([np.sum((score<threshold)*(polys[n]&a)*weight,axis=(1,2))/np.sum((polys[n]&a)*weight) if np.any(polys[n]&a) else np.zeros(len(score)) for n in names]).T
 x=pp>np.quantile(pp,.9,axis=0)
 print(mode,threshold,'regions',sum(x.sum(0)>0),'p50 run months',np.median([e-s for X in x.T for s,e in zip(np.flatnonzero(np.diff(np.r_[0,X.astype(int),0])==1),np.flatnonzero(np.diff(np.r_[0,X.astype(int),0])==-1))]),flush=True)
 def report(a,b,x,N):
  print(N,'iid',a.sum()//2,'shift',b.sum()//2,'shared',(a&b).sum()//2,'months',len(x),flush=True)
 a0,b0=network(x);report(a0,b0,x,'full')
 for k in [a0,b0]:
  ch=x&(x@k>0)
  print('static full graph first and last',*[round(ch[rows].sum()/x[rows].sum(),4) for rows in [years<=2002,years>2002]],flush=True)
 a0,b0=network(x[years<=2002]);report(a0,b0,x[years<=2002],'early train')
 a1,b1=network(x[years>2002]);report(a1,b1,x[years>2002],'late network')
 for k in [a0,b0]:
  ch=x&(x@k>0)
  print('early graph first and last',*[round(ch[rows].sum()/x[rows].sum(),4) for rows in [years<=2002,years>2002]],flush=True)
 for rows in [years<=2002,years>2002]:
  xa=x[rows].astype(int); ma=xa.sum(0);co=xa.T@xa
  for g in [a0,b0]:
   s=int(g.sum())
   print('fixed graph observed vs product of marginals',co[g].sum()/s if s else None,(ma[:,None]*ma[None,:])[g].sum()/len(xa)/s if s else None,flush=True)
if __name__=='__main__':
 assert len(names)==44
 for m in ['z','rank']:
  for t in [-1,-2]: band(land.astype(bool),m,t)
