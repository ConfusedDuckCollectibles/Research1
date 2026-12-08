import urllib.request as u, urllib.error as e, tempfile,os,pyarrow.parquet as pq,re
class Stop(u.HTTPRedirectHandler):
 def redirect_request(self,*args,**kwargs): return None
base='https://mast.stsci.edu/search/roman_wfi/api/v0.1/retrieve_product'
def metadata(name):
 try:u.build_opener(Stop).open(base+'?product_name='+name,timeout=15)
 except e.HTTPError as r:
  assert r.code==307,r.code
  url=r.headers['location']
 f=tempfile.TemporaryFile()
 def get_range(h):
  t=u.urlopen(u.Request(url,headers={'Range':h}),timeout=20); content=t.read()
  m=re.fullmatch(r'bytes (\d+)-(\d+)/(\d+)',t.headers.get('Content-Range',''))
  if not m:raise ValueError(t.status)
  a,b,n=map(int,m.groups());assert b+1-a==len(content)
  f.seek(a);f.write(content);f.truncate(n);return a,content
 a,b=get_range('bytes=-262144')
 assert b[-4:]==b'PAR1'
 footer=int.from_bytes(b[-8:-4],'little')
 if footer+8>len(b):get_range(f'bytes={a+len(b)-8-footer}-{a-1}')
 f.seek(0);f.write(b'PAR1');f.flush()
 p=pq.ParquetFile(f)
 return f,p,get_range
if __name__=='__main__':
 import sys
 f,p,g=metadata(sys.argv[1]);print(p.metadata.num_rows,p.num_row_groups,p.schema.names)
 md=p.metadata.row_group(0)
 for i in range(md.num_columns):
  c=md.column(i)
  print(c.path_in_schema,c.total_compressed_size,c.data_page_offset)
