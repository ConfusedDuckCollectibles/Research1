"""Retrieve pinned published source files. Redistribution is not needed."""
from pathlib import Path
import hashlib,subprocess,zipfile,sys
def main():
 subset=set(sys.argv[1:])
 for line in Path('sources.tsv').read_text().splitlines():
  name,url,sha=line.split('\t'); p=Path(name)
  if subset and name not in subset:continue
  p.parent.mkdir(exist_ok=True,parents=True)
  if not p.exists():
   tmp=p.with_suffix(p.suffix+'.tmp')
   subprocess.run(['curl','-fLsS','--retry','2','--max-time','120',url,'-o',str(tmp)],check=True)
  else:tmp=p
  with tmp.open('rb') as f:
   if hashlib.file_digest(f,'sha256').hexdigest()!=sha:raise RuntimeError(f'checksum mismatch: {tmp}')
  if tmp!=p:tmp.rename(p)
  print(name)
 if Path('gw.zip').exists():
  with zipfile.ZipFile('gw.zip') as z:
   for stem in ['NRSur_original_colored','NRSur_filtered_colored']:
    name=stem+'.txt'
    Path(name).write_bytes(z.read('GW250114_horizon_signatures/fig_2_6/data/'+name))
if __name__=='__main__':main()
