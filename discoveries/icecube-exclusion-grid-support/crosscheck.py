"""Independent, array-free audit of the evaluated upper endpoints."""
import json,sys
from pathlib import Path
base=Path(sys.argv[1])
def j(p):return json.loads(p.read_text())
R=j(base/'limits.json')['limits_95cl']
stats={}
all_top=[]
for m,dclass in R.items():
 for d,cclass in dclass.items():
  for c,table in cclass.items():
   accum=stats.setdefault((d,c),[0,0,0,0]);look={}
   for plane in ['mev','ultralight']:
    g=j(base/'chi2'/f'{m}__{plane}__{d}__{c}.json')
    for x,Y in map(tuple,zip(g['log10_mass_eV'],g['chi2'])):
     k=tuple([plane,format(x,'.6g')])
     F=[a for a,y in zip(g['log10_coupling'],Y) if y is not None]
     assert k not in look and F
     look[k]=(max(F),min(F))
   for s in table['masses']:
    high,low=look[s['plane'],format(s['log10_mass_eV'],'.6g')]
    upper=s['highest_coupling_computed']
    v=s['excluded_log10_coupling']
    accum[0]+=1;accum[1]+=upper-high>.000061
    accum[2]+=bool(v) and max(a[1] for a in v)-high>.000061
    accum[3]+=bool(v)
    if v:all_top.append((max(a[1] for a in v)-high,m,d,c,s['log10_mass_eV']))
print('Independent checks; rows, metadata beyond grid, exclusion beyond grid, nonempty:')
for k,z in sorted(stats.items()):print(k,z)
expect={'icecube_mese_flavor_spectrum':[1624,526,296],'projected_eight_telescopes':[1624,526,306]}
assert all(z[:3]==expect[k[0]] for k,z in stats.items())
print('largest exclusion-range extension in log10 coupling:',max(all_top))
