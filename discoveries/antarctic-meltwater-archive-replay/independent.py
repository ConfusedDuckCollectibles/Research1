import zipfile, tempfile, subprocess, os,re
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
def pair(day):
 with tempfile.TemporaryDirectory(dir='/tmp') as t:
  with zipfile.ZipFile('Data.zip') as z:
   a=z.extract(f'Data/Level_0/LF_{day}.tif',t); b=z.extract(f'Data/Level_1/LF_{day}_L1.tif',t)
  vals=subprocess.check_output(['./mirror',a,b],text=True).splitlines()
  return (day,*[float(x.rsplit(' ',2)[-2]) for x in vals])
if __name__=='__main__':
 import json,sys
 rows=json.load(open('full-metrics.json'))
 with ProcessPoolExecutor(5) as p:
  err=max(max(abs(x[1]-y[1]),abs(x[2]-y[2])) for x,y in zip(rows,p.map(pair,[x[0] for x in rows],chunksize=2)))
 print(len(rows),err)
 assert err<1e-6
