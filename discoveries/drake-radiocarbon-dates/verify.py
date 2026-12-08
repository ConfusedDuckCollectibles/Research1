from collections import Counter,defaultdict
import csv
from datetime import datetime
from decimal import Decimal
from io import StringIO
import hashlib
from pathlib import Path
import re
import sys
from urllib.request import urlretrieve

root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
root.mkdir(exist_ok=True)
urls={
 'ship_dic_delta14c_combined.csv':'https://zenodo.org/api/records/22100029/files/ship_dic_delta14c_combined.csv/content',
 'noaa.csv':'https://www.ncei.noaa.gov/data/oceans/ncei/ocads/data/0144979/C14_DrakePassage_Data.csv',
 'noaa.txt':'https://www.ncei.noaa.gov/data/oceans/ncei/ocads/data/0144979/C14_DrakePassage_Original_Data.txt',
}
for line in (Path(__file__).with_name('inputs.sha256')).read_text().splitlines():
 hash_,key=line.split()
 p=root/key
 if not p.exists():urlretrieve(urls[key],p)
 assert hashlib.sha256(p.read_bytes()).hexdigest()==hash_,key

def dec(v):
 return Decimal(v)

with (root/'ship_dic_delta14c_combined.csv').open(newline='',encoding='utf-8-sig') as f:
 ship=list(csv.DictReader(f))
noaa=(root/'noaa.csv').read_text(encoding='utf-8-sig',errors='replace')
noaa=noaa[noaa.index('CRUISE_NO,CRUISE_NAME,DATE,STNNBR'):]
oc=[q for q in csv.DictReader(StringIO(noaa)) if re.fullmatch(r'\d{8}',q['DATE'] or '')]
raw=(root/'noaa.txt').read_text(encoding='latin-1').splitlines()
tx=[q for q in csv.DictReader([raw[0],*raw[2:]],delimiter='\t') if q['DATE'] and q['DATE'].strip()]
def norm(s): return ''.join(s.split())
def key(r,id,v):
 return (norm(r[id]),dec(r['LATITUDE']),dec(r['LONGITUDE']),dec(r['DEPTH']),dec(v))
a,b=defaultdict(set),defaultdict(set)
for q in oc:a[key(q,'CRUISE_NAME',q['DEL14C'])].add(datetime.strptime(q['DATE'],'%Y%m%d').date())
for q in tx:
 for v in [q['DELC14'],q.get('AVERAGE')]:
  if v and v.strip():
   try:b[key(q,'CRUISE_NAME',v)].add(datetime.strptime(q['DATE'].strip(),'%m/%d/%Y').date())
   except (ValueError,ArithmeticError):pass
matched={}
for row,q in enumerate(ship,1):
 if q['YEAR']!='-9999.0':continue
 assert q['SOURCE']=='Guilderson et al. 2012' and q['MONTH']==q['DAY']=='-9999.0'
 k=key(q,'EXPOCODE',q['DELC14'])
 assert len(a[k])==len(b[k])==1
 v,w=next(iter(a[k])),next(iter(b[k]))
 assert v.year==w.year
 expected=2000+int(re.fullmatch(r'LMG(\d{2})-\d+',q['EXPOCODE'])[1])
 status='cruise_year_conflict' if expected!=v.year else 'day_conflict' if v!=w else 'full_date_agreement'
 matched[row]=(q,v,w,status)
assert len(matched)==175
counts=Counter(w for _,_,_,w in matched.values())
print('Joint match, exact noaa dates and agreement on year:',len(matched),
      sum(v==w for _,v,w,_ in matched.values()))
print('Year counts:',sorted(Counter(v.year for _,v,_,_ in matched.values()).items()))
print('Patch rules:',dict(sorted(counts.items())))
print('Conflicting days by cruise:',sorted(Counter(q['EXPOCODE'] for q,v,w,_ in matched.values() if v!=w).items()))
assert counts=={'full_date_agreement':147,'day_conflict':21,'cruise_year_conflict':7}

with (root/'date-patch.csv').open('w',newline='') as f:
 out=csv.writer(f,lineterminator='\n')
 out.writerow(['data_row_1_based','cruise','noaa_exchange_date','noaa_original_date',
               'recovered_year','recovered_month','recovered_day','status'])
 for row,(q,v,w,k) in matched.items():
  out.writerow([row,q['EXPOCODE'],v,w,
      v.year if k!='cruise_year_conflict' else '',
      v.month if k=='full_date_agreement' else '',
      v.day if k=='full_date_agreement' else '',k])
for depth in [20,50]:
 for qc in [False,True]:
  def incl(q):
   return (not qc or q['DELC14QC']=='2') and -64<=dec(q['LATITUDE'])<=-54 and -68<=dec(q['LONGITUDE'])<=-60 and 0<=dec(q['DEPTH'])<=depth
  def meant(a):return f'{sum(a)/len(a):.3f}' if a else 'NA'
  for epoch in [2000,2010]:
   previous=[dec(q['DELC14']) for q in ship if epoch<=dec(q['YEAR'])<epoch+10 and incl(q)]
   trusted=[dec(q['DELC14']) for q,v,w,k in matched.values() if k!='cruise_year_conflict' and epoch<=v.year<epoch+10 and incl(q)]
   all_noaa=[dec(q['DELC14']) for q,v,w,k in matched.values() if epoch<=v.year<epoch+10 and incl(q)]
   print(f'<= {depth} m; '+('QC2' if qc else 'all QC')+f'; {epoch}s;',
        f'old={len(previous)},{meant(previous)}; safe={len(previous+trusted)},{meant(previous+trusted)}; all NOAAs={len(previous+all_noaa)},{meant(previous+all_noaa)}')
