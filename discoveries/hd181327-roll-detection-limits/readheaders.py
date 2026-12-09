"""Extract selected public JWST FITS primary-header cards without FITS dependencies."""
from pathlib import Path
import sys,re,json
keyset="DATE-OBS TIME-OBS EXPSTART EXPEND PA_V3 V3I_YANG ROLL_REF VPARITY FILTER CORONMSK SUBARRAY PROGRAM OBSERVTN VISIT_ID TARGNAME".split()
def parse(path):
 d=Path(path).read_bytes()
 assert d[:8]==b'SIMPLE  '
 out={}
 for ext in range(2):
    hd={}
    stop=None
    for j in range(0,len(d),80):
     c=d[j:j+80].decode('ascii')
     k=c[:8].strip()
     if k=='END':stop=j+80;break
     if c[8:10]=='= ':
      v=c[10:].strip()
      if v.startswith("'"):v=v.split("'")[1].strip()
      else:
       v=v.split('/')[0].strip()
       try:v=float(v)
       except ValueError:pass
      hd[k]=v
    assert stop is not None
    if ext==0:assert hd['NAXIS']==0
    else:assert hd['XTENSION']=='IMAGE'
    for k in keyset:
     if k in hd and k not in out:out[k]=hd[k]
    d=d[((stop+2879)//2880)*2880:]
 return out
x=[parse(a) for a in sys.argv[1:]]
assert [i['OBSERVTN'] for i in x]==['006','007']
assert all(i['DATE-OBS']=='2023-09-04' for i in x)
print(json.dumps(x,indent=2))
