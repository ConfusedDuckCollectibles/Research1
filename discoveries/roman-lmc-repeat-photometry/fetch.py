import json,urllib.request,concurrent.futures
from pathlib import Path
names=['r010180200100100'+p+'_0001_'+s+'_f146' for p,s in [('2187','wfi18'),('2180','wfi18'),('2213','wfi02'),('2199','wfi03'),('2199','wfi02'),('2213','wfi03')]]
def fetch(n):
 name=n+'_cat.parquet'
 try:
  with urllib.request.urlopen('https://mast.stsci.edu/search/roman/api/v0.1/get_product_dl_info?product_name='+name,timeout=30) as r:j=json.load(r)
  with urllib.request.urlopen(j['url'],timeout=30) as r: data=r.read()
  assert data[:4]==b'PAR1'==data[-4:]
  Path(n+'.parquet').write_bytes(data)
  return (n,len(data))
 except Exception as e: return n,getattr(e,'code',type(e).__name__)
with concurrent.futures.ThreadPoolExecutor(6) as t:
 results=list(t.map(fetch,names))
 print(*results,sep='\n',flush=True)
 if not all(isinstance(n,int) for _,n in results):raise SystemExit('One or more public products could not be fetched')
