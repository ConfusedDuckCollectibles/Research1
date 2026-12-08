import numpy as np, zipfile, os,sys,re,json
from osgeo import gdal
from concurrent.futures import ProcessPoolExecutor
from collections import defaultdict
from statistics import mean
gdal.UseExceptions()
def row(d):
 f='Data.zip'
 g=[]
 for p in (f'Data/Level_0/LF_{d}.tif',f'Data/Level_1/LF_{d}_L1.tif'):
  x=gdal.Open('/vsizip/'+os.path.abspath(f)+'/'+p)
  assert x.GetGeoTransform()==(-3388000,1000,0,3388000,0,-1000)
  a=x.ReadAsArray(buf_type=gdal.GDT_Float32)
  good=(a>0)&(a<=1)
  g.append(float(a[good].sum(dtype=np.float64)))
 return d,*g
if __name__=='__main__':
 with zipfile.ZipFile('Data.zip') as f:
  ds=[m[1] for n in f.namelist() if (m:=re.fullmatch(r'Data/Level_0/LF_(\d{8}).tif',n))]
 # Dec 15 through Feb 15 as a defined, not chosen from outcomes maximum window.
 with ProcessPoolExecutor(6) as p:rows=list(p.map(row,ds,chunksize=2))
 yr=defaultdict(list); mo=defaultdict(list)
 for d,a,b in rows:
  y=int(d[:4])-int(d[4:6] in ('01','02'))
  yr[y].append((d,a,b));mo[d[4:]].append((a,b))
 with open("full-metrics.json","w") as f:json.dump(rows,f)
 out={}
 for y,r in sorted(yr.items()):
  a=max(r,key=lambda z:z[1]); b=max(r,key=lambda z:z[2])
  out[y]=(len(r),a[:2],(b[0],b[2]))
 print(json.dumps(out))
 print('Across melt seasons mean maxima:',mean(v[1][1] for v in out.values()),mean(v[2][1] for v in out.values()))
 print('Bins with different maxima',sum(v[1][0]!=v[2][0] for v in out.values()),len(out))
 print('Mean same calendar label',[(k,len(x),mean(a for a,b in x),mean(b for a,b in x)) for k,x in sorted(mo.items())])
