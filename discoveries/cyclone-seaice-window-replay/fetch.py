from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from urllib.request import urlretrieve
YEARS=(*range(1982,1992),*range(2010,2020))
REF='3d7bdbe3c3e712f88058e1e26d595b821fb2116d'
BASE='https://raw.githubusercontent.com/c-mundi/global-ice-area/'+REF+'/'
files=[f'{h}_data/{p}' for h in ['nh','sh'] for y in YEARS for p in [f'census/census_{y}.csv',f'area/{y}_area.nc',f'seaice/{y}_seaice.nc']]
files += [f"source_data/figure_4/L{h}_Y{e}_bars.csv" for h in (0,1) for e in (0,1)]
def get(p):
 out=Path("fig4",p.split("/")[-1]) if p.startswith("source_data/") else Path(p)
 if not out.exists():
  out.parent.mkdir(parents=True,exist_ok=True)
  urlretrieve(BASE+p,out)
if __name__=='__main__':
 with ThreadPoolExecutor(14) as t:list(t.map(get,files))
