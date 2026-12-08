from pqrange import metadata
import concurrent.futures,sys
import numpy as np
from pathlib import Path
import pyarrow.parquet as pq
cols=['ra','dec','fwhm','nn_distance','aper04_flux','aper08_flux','psf_flux','psf_flux_err','image_flags','psf_flags']
def get(name):
 out=Path(name+'.npz')
 if out.exists():return
 try:
  f,p,g=metadata(name)
  md=p.metadata.row_group(0);a=[]
  assert p.num_row_groups==1
  for i in range(md.num_columns):
   c=md.column(i)
   if c.path_in_schema in cols:
    s=min(c.data_page_offset,c.dictionary_page_offset or c.data_page_offset)
    a.append([s,s+c.total_compressed_size-1])
  groups=[]
  for lo,hi in sorted(a):
   if not groups or lo>groups[-1][1]+70000:groups.append([lo,hi])
   else:groups[-1][1]=max(hi,groups[-1][1])
  for lo,hi in groups:g(f'bytes={lo}-{hi}')
  f.flush();v=p.read(columns=cols)
  np.savez_compressed(out,**{c:v[c].to_numpy() for c in cols})
  print(name,len(v),sum(b-a+1 for a,b in groups),flush=True)
 except Exception as e: print(name,'error',repr(e),flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=10) as t:list(t.map(get,sys.argv[1:]))
