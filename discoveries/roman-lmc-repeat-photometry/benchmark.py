import itertools, glob, hashlib, json, sys
import numpy as np
from scipy.spatial import cKDTree
import pyarrow.parquet as pq
M=['psf','aper02','aper04','aper08','aper16']
C=['ra_psf','dec_psf','ra_centroid_win','dec_centroid_win','x_psf','y_psf','nn_distance','psf_flags','warning_flags','image_flags','image_flags2','is_extended']+[m+'_flux'+s for m in M for s in ('','_err')]
def load(path):
 f=pq.ParquetFile(path);t=f.read(columns=C)
 print(path,f.metadata.num_rows,hashlib.sha256(open(path,'rb').read()).hexdigest(),*[f.metadata.metadata[b'roman.meta.'+k].decode() for k in (b'exposure.start_time',b'instrument.optical_element',b'calibration_software_version',b'ref_file.crds.context')],flush=True)
 return {k:t[k].to_numpy() for k in C}
def matches(a,b,typ,rad):
 def coords(t):
  r,d=np.deg2rad([t['ra_'+typ],t['dec_'+typ]])
  return np.array([np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]).T
 A,B=map(coords,[a,b]);ia=np.flatnonzero(np.isfinite(A).all(1));ib=np.flatnonzero(np.isfinite(B).all(1))
 d,j=cKDTree(B[ib]).query(A[ia]);rev=cKDTree(A[ia]).query(B[ib])[1]
 ok=(rev[j]==np.arange(len(ia)))&(d<rad/206264.806247)
 return ia[ok],ib[j[ok]],d[ok]*206264.806247
def calculate(a,b,typ='psf',rad=.1):
 ia,ib,r=matches(a,b,typ,rad)
 a,b=({k:v[i] for k,v in s.items()}for s,i in ((a,ia),(b,ib)))
 q=np.ones(len(ia),bool)
 for t in [a,b]:
  for k in ('psf_flags','warning_flags','image_flags','image_flags2','is_extended'):q&=t[k]==0
  for k in ('x_psf','y_psf'):q &= (t[k]>50)&(t[k]<4040)
 print(typ,rad,'matched/clean',len(q),q.sum(),'med sep',np.median(r[q]))
 crowd=np.minimum(a['nn_distance'],b['nn_distance'])
 f=np.sqrt(np.maximum(0,a['psf_flux'])*np.maximum(0,b['psf_flux']))
 tiles=((np.nan_to_num(a['x_psf'])//256).astype(int)+16*(np.nan_to_num(a['y_psf'])//256).astype(int)).clip(0,255)
 holdout=(tiles%16+tiles//16)%2==1
 rng=np.random.default_rng(20261208)
 def estimate(flags,m):
  s=np.bincount(tiles[m],minlength=256);h=np.bincount(tiles[m],weights=flags[m],minlength=256)
  repeat=rng.multinomial(128,[1/128]*128,size=1500)
  return int(h.sum()),int(s.sum()),np.quantile((repeat@h[odd])/(repeat@s[odd]),[.025,.975]).round(4).tolist()
 odd=((np.arange(256)%16+np.arange(256)//16)%2==1)
 for l,u in [(10000,30000),(30000,100000)]:
  for category in ('crowded','isolated'):
   subset=q&(f>=l)&(f<u)
   subset &= ((crowd>=.5)&(crowd<.8)) if category=='crowded' else (crowd>=1.2)
   for method in M:
    F,G,E,H=(t[method+'_flux'+s]for t,s in [(a,''),(b,''),(a,'_err'),(b,'_err')])
    k=subset&(F>0)&(G>0)&(E>0)&(H>0)&np.isfinite(F+G+E+H)
    tr,te=k&~holdout,k&holdout
    diff=np.zeros(len(k));sig=np.ones(len(k))
    diff[k]=-2.5*np.log10(F[k]/G[k])
    sig[k]=2.5/np.log(10)*np.hypot(E[k]/F[k],H[k]/G[k])
    off=np.median(diff[tr]);z=(diff-off)/sig
    nb,n,ci=estimate(abs(z)>5,te)
    dd=diff[te]-off
    emp=1.4826*np.median(abs(dd-np.median(dd)))
    print(l,u,category,method,nb,n,round(nb/n,5),ci,round(emp,6),round(np.median(sig[te]),6))
if __name__=='__main__':
 pairs=[('2180','2187','18'),('2199','2213','02'),('2199','2213','03')]
 for l,r,det in pairs:
  a,b=[load(glob.glob('*'+x+'_0001_wfi'+det+'_f146.parquet')[0])for x in (l,r)]
  for typ,rad in [('psf',.1),('centroid_win',.06)]:calculate(a,b,typ,rad)
