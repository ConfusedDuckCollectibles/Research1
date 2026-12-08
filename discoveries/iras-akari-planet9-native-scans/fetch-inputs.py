"""Retrieve only public NASA/IPAC and JPL inputs; no upstream scripts executed."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urlencode,urlsplit
from urllib.request import urlopen
import re
IRSA='https://irsa.ipac.caltech.edu'
LOC='02h22m57.8s -48d30m44.9s'
def get(url,p):
    u=urlsplit(url)
    if u.scheme!='https' or u.hostname not in ['irsa.ipac.caltech.edu','ssd.jpl.nasa.gov']:
        raise ValueError(url)
    p=Path(p)
    if p.exists() and p.stat().st_size>0:return p.read_text()
    s=urlopen(url,timeout=180).read().decode()
    p.write_text(s)
    return s
def workspace(xml,k):
    return re.search(r'(https://[^\s<>]+?/)(?=b'+str(k)+r'_summary.tbl)',xml).group(1)
def request(k,loc):return IRSA+'/cgi-bin/Scanpi/nph-scanpi?'+urlencode({'locstr':loc,'band'+str(k):('60um' if k==3 else '100um'),'mode':'PI'})
def wave(k):
    xml=get(request(k,LOC),'scanpi-'+('60' if k==3 else '100')+'.xml')
    base=workspace(xml,k)
    name=f'b{k}_summary.tbl'
    summ=get(base+name,name)
    pat=r'href="[^"]+/(b'+str(k)+r'_\d{3}_\d+_\d+_srcfit.tbl)"'
    ids=list(dict.fromkeys(re.findall(pat,summ)))
    if len(ids)!=(12 if k==3 else 14):
        raise RuntimeError(f'Unexpected SCANPI input count, band {k}: {len(ids)}')
    raw=Path('native' if k==3 else 'band4');raw.mkdir(exist_ok=True)
    flux=Path('scan-tables' if k==3 else 'band4');flux.mkdir(exist_ok=True)
    def scan(j):
        f=j.replace('_srcfit','_offset')
        get(base+f'b{k}/'+j,flux/j)
        get(base+f'b{k}/'+f,raw/f)
    with ThreadPoolExecutor(8) as p:list(p.map(scan,ids))
def control(i,loc):
    xml=get(request(3,loc),f'scanpi-control-{i}.xml')
    get(workspace(xml,3)+'b3_summary.tbl',f'control-{i}-summary.tbl')
def epoch():
    q=dict(COMMAND="'399'",CENTER="'500@10'",MAKE_EPHEM="'YES'",EPHEM_TYPE="'VECTORS'",
        START_TIME="'1983-06-26'",STOP_TIME="'1983-09-02'",STEP_SIZE="'1d'",OUT_UNITS="'AU-D'",
        REF_PLANE="'ECLIPTIC'",VEC_TABLE="'2'",CSV_FORMAT="'YES'",format='text')
    raw=get('https://ssd.jpl.nasa.gov/api/horizons.api?'+urlencode(q),'earth-horizons.txt')
    # Horizons prepends a generation timestamp; pin only the numerical ephemeris.
    values=raw.split('$$SOE',1)[1].split('$$EOE',1)[0].strip()+'\n'
    Path('earth-vectors.txt').write_text(values)
with ThreadPoolExecutor(5) as p:
    jobs=[p.submit(wave,k) for k in [3,4]]
    jobs.extend([p.submit(epoch),p.submit(control,1,'02h16m13.080s -49d27m28.11s Equ J2000'),
                  p.submit(control,2,'02h38m13.628s -47d38m06.51s Equ J2000')])
    for fut in jobs:fut.result()
print('Public IRAS inputs and JPL ephemeris available')
