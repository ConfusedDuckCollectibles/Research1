from pathlib import Path
from collections import defaultdict,Counter
from itertools import combinations
from csv import DictReader
from math import log, exp, erf, sqrt, log1p
from statistics import median,mean
import hashlib
regions=['central congolian lowland forests','eastern congolian swamp forests','western congolian swamp forests']
srcs={'modis': 'Burned Area (km^2)', 'viirs': 'Burned Area (km^2)', 'blend': 'Burned Area (km^2)', 'atlas':'Number of Fires'}
def read(name,col):
    m=defaultdict(dict)
    cats=set()
    p=Path(name+'.csv')
    if not p.exists(): return {}
    with p.open() as f:
        rows=DictReader(r for r in f if r.startswith('"'))
        for r in rows:
            reg=r['Region Name'].strip().casefold()
            if r['Regional Layer']!='Ecoregions' or reg not in regions:continue
            assert (r['Fire Season Start Month'],r['Fire Season End Month'])==('3','2')
            y=int(r['Fire Season Start Year'])
            assert y+1==int(r['Fire Season End Year'])
            cls=r.get('Land Cover','').strip()
            cats.add(cls)
            k=reg if cls=='' else reg+':'+cls
            if r[col]=='NA':continue
            assert y not in m[k]
            m[k][y]=float(r[col])
    print(name,'classes',sorted(cats))
    return m
D={f:read(f,var) for f,var in srcs.items()}
def stat(m,years):
    pairs=[(y,m[y]) for y in years if y in m]
    if len(pairs)<3 or not all(v>0 for y,v in pairs):return ()
    slopes=[(log(b)-log(a))/(t-s) for (s,a),(t,b) in combinations(pairs,2)]
    s=median(slopes)
    # Separate estimator: least squares of log burned area on year.
    x=[y for y,v in pairs];q=[log(v) for y,v in pairs]; xm=mean(x); ym=mean(q)
    ols=sum((i-xm)*(j-ym) for i,j in zip(x,q))/sum((i-xm)**2 for i in x)
    tau=sum(1 if a<b else -1 if a>b else 0 for (_,a),(_,b) in combinations(pairs,2))/len(slopes)
    return tuple(round(v,3) for v in (100*(exp(s)-1),100*(exp(ols)-1),tau))
for src,data in D.items():
    assert not data or all(any(k.startswith(r) for k in data) for r in regions)
    for region,vals in sorted(data.items()):
        cuts=[range(2003,2022),range(2013,2026),[y for y in range(2013,2026) if y not in [2023,2024]]]
        print(src,region,(min(vals),max(vals)),[stat(vals,ys) for ys in cuts],[(y,round(vals[y])) for y in [2023,2024,2025] if y in vals])
# Independent extraction/trend consistency: all three sources differ in level;
# compare direction on fixed identical years, not as independent statistical tests.
for reg in regions:
    if not D['viirs'] or not D['blend']:continue
    a=D['viirs'][reg];b=D['blend'][reg];common=set(a)&set(b)
    print('products',reg,len(common),'2025 / 2024',round(a[2025]/a[2024],3),round(b[2025]/b[2024],3),
          'abs output ratio median blend/viirs',round(median(b[y]/a[y] for y in common),3))
def brief(d,ys):return stat(d,ys)[0]
for reg in regions:
    triple={}
    for name in ('viirs','blend','modis'):
        a=D[name]
        if not a:continue
        key=reg if reg in a else next(k for k in a if k.startswith(reg+':') and any(x in k.lower() for x in ('all land',':all','total')))
        triple[name]=a[key]
    ref=triple['viirs']
    for src,d in triple.items():
        if src=='viirs':continue
        years=sorted(set(ref)&set(d));rat={y:d[y]/ref[y] for y in years}
        kept=[y for y in years if y not in (2023,2024)]
        print('sensor-ratio drift',reg,src,'vs VIIRS',brief(rat,years),brief(rat,kept),
              'half medians',round(median(rat[y] for y in years[:5]),3),
              round(median(rat[y] for y in years[-5:]),3))
# Fixed known sensor transition (January 2019); remove March 2018–February
# 2019 season that spans both regimes. No change-point date search.
for reg in regions:
    a=D['viirs'][reg]; b=D['blend'][reg]
    q={y:b[y]/a[y] for y in set(a)&set(b)}
    era={}
    for s,e in [(2013,2017),(2019,2025)]:
        cols=[round(stat(t,range(s,e+1))[0],3) for t in [a,b,q]]
        era[(s,e)]=(cols,round(median(q[y] for y in range(s,e+1)),3))
    print('MRBA60 bridge diagnostic',reg,era)
for reg in regions:
    for src in ['viirs','blend','modis']:
        ds=D[src]; key=next((k for k in ds if k==reg or k.startswith(reg+':') and k[len(reg):].lower() in (':all',':total')),None)
        if key is None:continue
        v=ds[key]
        ys=sorted(set(v)&set(range(2013,2026)))
        for window,yy in [('all',ys),('no2023/24',[y for y in ys if y not in (2023,2024)]),('post19',[y for y in ys if y>=2019])]:
            cuts=[stat(v,[t for t in yy if t!=y])[0] for y in yy]
            print('delete-one',reg,src,window,(min(cuts),max(cuts)))
