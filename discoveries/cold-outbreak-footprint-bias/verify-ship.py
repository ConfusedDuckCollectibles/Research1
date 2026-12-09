"""Optional: python verify-ship.py SONDE.zip (about 93 MB from Mie University)."""
import csv, io, re, sys
from zipfile import ZipFile
with ZipFile(sys.argv[1]) as z:
    stem='F2023012419S1100805'
    standard=z.read('SONDE/GEN/'+stem+'OBS.REC').decode('ascii')
    v=re.search(r'^ +500 +(\d+) +(-[\d.]+)',standard,re.M)
    assert v and float(v[2])==-45.3
    raw=csv.reader(io.StringIO(z.read('SONDE/CSV/'+stem+'.CSV').decode('ascii',errors='replace')))
    fields=None
    hits={}
    for row in raw:
        if row and row[0].startswith('Time(LT UTC'):
            fields={k.strip():j for j,k in enumerate(row)}
        if fields is None or not row or row[0] not in ('19:45:36','19:45:37'):continue
        vals=[row[fields[x]].strip() for x in ('Press0','Temp0','Height','ST','FE')]
        if vals[3:]!=['7','0000']:continue
        if vals[0] in ('500.4','499.9'):hits[row[0]]=list(map(float,vals[:3]))
    assert list(hits)==['19:45:36','19:45:37']
    assert [r[:2] for r in hits.values()]==[[500.4,-45.5],[499.9,-45.5]]
    print('Published ship archive: standard pressure table',v[2],'C; nearest raw bracketing pair',tuple(hits.items()),'(local time; hPa, C, m)')
