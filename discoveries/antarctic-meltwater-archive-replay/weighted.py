from area import *
from pyproj import Transformer,Proj
P=Proj('EPSG:3031')
T=Transformer.from_crs(3031,4326,always_xy=True)
def wr(d):
 z=[]
 for s in (f'Data/Level_0/LF_{d}.tif',f'Data/Level_1/LF_{d}_L1.tif'):
  a=gdal.Open('/vsizip/'+os.path.abspath('Data.zip')+'/'+s).ReadAsArray(buf_type=gdal.GDT_Float32)
  i,j=np.nonzero((a>0)&(a<=1)); lon,lat=T.transform(1000*(j+.5)-3388000,3388000-1000*(i+.5))
  f=P.get_factors(lon,lat).areal_scale
  z.append(float((a[i,j]/f).sum(dtype=np.float64)))
 return d,*z
if __name__=='__main__':
 import statistics
 rr=json.load(open('full-metrics.json'))
 with ProcessPoolExecutor(5) as p:
  rows=list(p.map(wr,[d for d,a,b in rr if d[4:] in ('0117','0125','0210')],chunksize=2))
 for key in ('0117','0125','0210'):
  sel=[x for x in rows if x[0][4:]==key]
  print(key,len(sel),*[statistics.mean(x[i] for x in sel) for i in (1,2)],flush=True)
