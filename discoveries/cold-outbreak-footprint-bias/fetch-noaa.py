from concurrent.futures import ThreadPoolExecutor
from urllib.request import urlopen
from datetime import date,timedelta
from pathlib import Path
from urllib.parse import quote
import re,time
def query(year):
    f=Path(f'ncep/{year}.ascii')
    n=(date(year+1,1,1)-date(year,1,1)).days if year<2023 else 31
    url=f'https://psl.noaa.gov/thredds/dodsC/Datasets/ncep.reanalysis.dailyavgs/pressure/air.{year}.nc.ascii?' + quote(f'air[0:1:{n-1}][5:1:5][21:1:22][0:1:143]',safe=':')
    if f.exists() and f.stat().st_size>1000:return
    for retry in range(3):
        try:
            with urlopen(url,timeout=23) as g: b=g.read()
            assert b.count(b'\n[')==2*n and b'500.0' in b[-2500:],(year,len(b),b[:50],b.count(b'\n['))
            f.write_bytes(b)
            print(year,len(b),flush=True);return
        except Exception as e:
            print(year,retry,repr(e),flush=True);time.sleep(retry)
    raise RuntimeError(year)
Path('ncep').mkdir(exist_ok=True)
with ThreadPoolExecutor(8) as p:list(p.map(query,range(1982,2024)))
