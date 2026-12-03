"""Read selected public ZIP members using validated HTTP 206 byte ranges."""
import zipfile,re,subprocess,tempfile
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
URL='https://zenodo.org/api/records/19939742/files/ringdown.zip/content'
N=10590117308
def get(start,end):
 with tempfile.TemporaryDirectory() as t:
  out=Path(t,'bytes');hdr=Path(t,'headers')
  # The query separately keys byte ranges on intermediaries that cache by URL.
  url=URL+"?r="+str(start)
  subprocess.run(['curl','-fsSL','--retry','2','--max-time','35','--max-filesize',str(end-start+1),'-r',f'{start}-{end}','-D',str(hdr),'-o',str(out),url],check=True)
  h=hdr.read_text().lower()
  if not re.search(rf'content-range: bytes {start}-{end}/{N}\s',h):raise ValueError(h)
  b=out.read_bytes()
  assert len(b)==end-start+1
  return start,b
zpath=Path('remote.zip')
if not zpath.exists():
 a,b=get(N-1048576,N-1)
 with open(zpath,'wb') as f:f.seek(a);f.write(b)
def relevant(name):
 if name.startswith('__MACOSX/'):return False
 return bool(re.search(r'/acf/data/acf[HL]1_4kHz_20-1830Hz\.h5$|/analysis_data/data/(?:[0-9]+)M/strain_[LH]1_4kHz_0\.6s\.npz$|/l2/s-2l2m2n[012]\.dat$',name))
with zipfile.ZipFile(zpath) as z:
 members=sorted([i for i in z.infolist() if i.filename.startswith("ringdown/") and not i.filename.startswith("ringdown/injection/") and relevant(i.filename)],key=lambda m:m.header_offset)
 spans=[]
 for i in members:
  a,b=i.header_offset,i.header_offset+i.compress_size+8191
  if spans and a-spans[-1][1]<25000 and b-spans[-1][0]<2500000:
   spans[-1]=(spans[-1][0],max(b,spans[-1][1]))
  else:spans.append((a,b))
with ThreadPoolExecutor(max_workers=5) as e, open(zpath,'r+b') as out:
 for a,b in e.map(lambda t:get(*t),spans):
  out.seek(a);out.write(b)
with zipfile.ZipFile(zpath) as z:
 for m in members:
  b=z.read(m)  # zipfile verifies CRC
  p=Path(m.filename);assert ".." not in p.parts
  p.parent.mkdir(exist_ok=True,parents=True);p.write_bytes(b)
  print(m.CRC,len(b),m.filename)
