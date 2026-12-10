import ctypes as c, ctypes.util
import argparse, hashlib, re
from pathlib import Path
import numpy as np
N=c.CDLL(ctypes.util.find_library('netcdf'))
N.nc_strerror.restype=c.c_char_p
I=c.c_int;L=c.c_size_t;P=c.byref
def cmd(fn,*a):
 r=getattr(N,'nc_'+fn)(*a)
 if r:raise RuntimeError(fn,N.nc_strerror(r).decode())
class File:
 def __init__(self,p):
  self.i=I()
  cmd('open',str(p).encode(),0,P(self.i))
  n=I()
  cmd('inq_nvars',self.i,P(n))
  self.vars={}
  for j in range(n.value):
   q=c.create_string_buffer(512); typ=I(); dims=(I*1024)(); d=I();atts=I()
   cmd('inq_var',self.i,j,q,P(typ),P(d),dims,P(atts))
   shape=[];ds=[]
   for z in dims[:d.value]:
    v=L();nm=c.create_string_buffer(512);cmd('inq_dim',self.i,z,nm,P(v));shape.append(v.value);ds.append(nm.value.decode())
   self.vars[q.value.decode()]=(j,typ.value,tuple(shape),ds)
 def __getitem__(self,k):
  j,typ,s,_=self.vars[k]
  if typ==12:
   v=(c.c_char_p*int(np.prod(s)))()
   cmd('get_var_string',self.i,j,v);out=np.array([x.decode() for x in v]).reshape(s);cmd('free_string',L(len(v)),v);return out
  if typ==2:
   a=np.empty(s,dtype='S1');cmd('get_var_text',self.i,j,c.c_void_p(a.ctypes.data))
   return a.view(dtype='S'+str(a.shape[-1])).reshape(a.shape[:-1]).astype(str)
  a=np.empty(s,dtype=np.float64)
  cmd('get_var_double',self.i,j,c.c_void_p(a.ctypes.data))
  return a
 def attr(self,var,key):
  v=-1 if var is None else self.vars[var][0]
  l=L();cmd('inq_attlen',self.i,v,key.encode(),P(l))
  s=c.create_string_buffer(l.value+1);cmd('get_att_text',self.i,v,key.encode(),s);return s.value.decode()
def sha(path):
 with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read_file(path,digest):
 assert sha(path)==digest, f'Unexpected SHA-256: {path}'
 return File(path)
def slice_fields(f,k):
 data=np.empty((6,103,206),'f')
 cmd('get_vara_float',f.i,f.vars['sl'][0],(L*4)(k,0,0,0),(L*4)(1,6,103,206),c.c_void_p(data.ctypes.data))
 return data
def main():
 p=argparse.ArgumentParser()
 p.add_argument('--spatial',action='store_true',help='also verify the 20 pairs across the six published gridded snapshots')
 args=p.parse_args()
 old=read_file('ISMIP_2300_GMSL_data.nc','43aef4ba62d72f23816c1166bd6b5f2fd77653f2f7d218cb844a64c1ba7145df')
 f=read_file('2300_GMSL.nc','c9d46b43ccdbee3c2f3eb66e780227e18a513690ceb48d76a9e3d4921301d655')
 v=f['gmsl']; names=f['filenames']; years=f['year']
 assert v.shape==(490,5,286) and np.array_equal(years,np.arange(2015,2301))
 assert np.all(np.isfinite(v)) and np.array_equal(names,old['filenames'])
 assert np.array_equal(old['year'],years[:-1]) and np.array_equal(old['gmsl'],v[:,:,:-1])
 assert np.max(abs(v[:,:,-1]-(2*v[:,:,-2]-v[:,:,-3])))<1e-14
 a={n:i for i,n in enumerate(names)}
 assert len(a)==490
 pairs=[]
 for i,n in enumerate(names):
  m=re.fullmatch(r'IMAU_(UFEMISM[1-4])_((?:ctrlAE|expAE0[2-5])_.*)',str(n))
  if not m:continue
  j=a['IMAU_'+m[1]+'_AIS_IMAU_'+m[1]+'_'+m[2]]
  pairs.append((i,j))
 assert len(pairs)==20 and len({k for ij in pairs for k in ij})==40
 delta=np.array([np.max(abs(v[i]-v[j])) for i,j in pairs])
 assert (delta==0).sum()==15 and max(delta)<=2.23e-16
 print('GMSL alias pairs:',len(pairs),'exact:',sum(delta==0),'largest discrepancy:',max(delta))
 if args.spatial:
  z=read_file('slf_downsampled.nc','1421620cd082b3a595e1fd33cb8bbcb76019e1a8cf7244145b819e2621a335fe')
  assert z.vars['sl'][2]==(490,6,103,206)
  idx={s:i for i,s in enumerate(z['model'])}
  assert len(idx)==490 and set(idx)=={s.removesuffix('_SL.nc') for s in names}
  for i,j in pairs:
   b,c=[slice_fields(z,idx[names[k].removesuffix('_SL.nc')]) for k in (i,j)]
   assert np.array_equal(b,c,equal_nan=True)
  print('All spatial alias pairs match, across each of the six snapshots.')
 def e(n):
  m=re.search(r'_expAE(\d{2})_',n)
  return int(m[1]) if m else 0
 exp=np.array([e(n) for n in names])
 h=np.isin(exp,[2,3,4,5,11,12,13,14])
 l=np.isin(exp,[1,10])
 k=h.copy()
 k[[i for i,j in pairs]]=False
 assert h.sum()==244 and k.sum()==228 and l.sum()==71
 exact=h.copy()
 exact[[i for (i,j),d in zip(pairs,delta) if d==0]]=False
 g=v[:,1:4].sum(axis=1)
 print('year scenario n p05 median p95 count_ge_1m count_ge_2m')
 for year in (2100,2200,2299,2300):
  for label,m in [('all-high',h),('exact-dedup-high',exact),('verified-dedup-high',k),('all-low',l)]:
   z=g[m,year-2015]
   print(year,label,len(z),*(f'{x:.8f}' for x in np.quantile(z,[.05,.5,.95])),sum(z>=1),sum(z>=2))
 assert np.isclose(np.median(g[h,-1]),1.271348093403168)
 assert np.isclose(np.median(g[k,-1]),1.441319727657933)
if __name__=='__main__':main()
