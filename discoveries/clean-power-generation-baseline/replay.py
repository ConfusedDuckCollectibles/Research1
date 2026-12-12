"""Independent scalar replay of the renewable quantity conversion and sign thresholds."""
import csv
import hashlib
import io
import math
import sys
from pathlib import Path
from zipfile import ZipFile

archive = Path(sys.argv[1] if len(sys.argv) > 1 else "Clean_energy_avoided_emissions.zip")
assert hashlib.sha256(archive.read_bytes()).hexdigest() == (
    "61e35332ca58a843e594d9233b460f33b4b68d4a8f81a77ddc8dbf7e5902bc38"
)

def data(name):
 with ZipFile(archive) as z:
  with io.TextIOWrapper(z.open("Clean_energy_avoided_emissions/" + name), encoding="utf-8") as f:
   return list(csv.DictReader(l for l in f if not l.startswith("#")))
R={r['iso_code']:r for r in data('re_model/results/proj_2027_2028_country.csv')}
P={r['iso_code']:r for r in data('re_model/results/proj_2026_country.csv')}
M={(r['iso_code'],int(r['year'])):float(r['electricity_generation']) for r in data('re_model/results/re_country.csv')}
F={int(r['year']):r for r in data('gdp_model/results/combined_two_deployment.csv') if r['panel']=='Total' and r['deployment']=='central'}
E={y:float(r['combined_central']) for y,r in F.items()}
D={y:E[y]-float(r['blue']) for y,r in F.items()}
def gswitch(y,factor,cap=False):
 shifts={}; dem={}
 n=y-2026
 for i,r in R.items():
  g=factor(i,n); gen=float(r['gen26'])
  s,k,speed,sw=map(lambda k:float(r[k] or 0),('s26','K','r','sw26'))
  l=max(sw,gen*k/(1+(k/s-1)*math.exp(-speed*n))) if s>0 else sw
  assert abs(l-float(r[f'sw_log_{y}']))<4e-9
  floor=sw+n*sum(max(float(P[i][a+'26'])-float(P[i][a+'25']),0) for a in ('solar','wind'))
  assert abs(floor-float(r[f'sw_current_{y}']))<4e-9
  assert abs(max(floor,l)-float(r[f'sw_accelerated_{y}']))<4e-9
  new=max(floor,l*g)
  if cap:new=min(new,gen*g)
  # Independent coal and gas factors from the 2026 table; Gt CO2.
  w=(.95*float(P[i]['sh_coal'])+.45*float(P[i]['sh_gas']))/1000
  assert abs(1000*w-float(r['ef26']))<1e-12
  shifts[i]=w*(new-max(floor,l))
  dem[i]=w*gen*(g-1)
  # Separate replay using the archived fully assembled country rows.
  old_direct=float(r[f'sw_accelerated_{y}'])
  new_direct=max(float(r[f'sw_current_{y}']),g*float(r[f'sw_log_{y}']))
  if cap:new_direct=min(new_direct,gen*g)
  assert abs(shifts[i]-(new_direct-old_direct)*float(r['ef26'])/1000)<2e-12
 return shifts,dem
def hist(i,n):
 lo,hi=M.get((i,2019),0),M.get((i,2025),0)
 return (hi/lo)**(n/6) if min(lo,hi)>0 else 1
def show(label,f,cap=False):
 q={y:gswitch(y,f,cap) for y in (2027,2028)}
 s={y:math.fsum(x[0].values()) for y,x in q.items()}
 d={y:math.fsum(x[1].values()) for y,x in q.items()}
 z={y:E[y]-s[y] for y in q}
 annual=z[2028]-z[2027]
 print(label,'2027/28', z,'2028 minus 2027',annual, 'cap',cap)
 print('offset_2028',1-z[2028]/D[2028], 'uplift_2028', s[2028], 'CHN', q[2028][0]['CHN'])
 if annual<0:print('added carbon erasing annual decrease',-annual,'two-period marginal fossil share threshold',-annual/(d[2028]-d[2027]))
 return annual,z[2028]
def bisec(endpoint,cap=False):
 def score(g):
  a,z=(E[y]-math.fsum(gswitch(y,lambda i,n:(1+g)**n,cap)[0].values()) for y in [2027,2028])
  return z if endpoint else z-a
 lo,hi=0,0.15
 assert score(lo)>0>score(hi)
 for _ in range(45):
  x=(lo+hi)/2
  if score(x)>0:lo=x
  else:hi=x
 return (lo+hi)/2
def main():
 for name,f in [('fixed',lambda i,n:1),('annual 3.6%',lambda i,n:1.036**n),('2027 3.8%; 2028 3.6%',lambda i,n:1.038*1.036**(n-1)),('country historical',hist),('3.6% except China fixed',lambda i,n:1 if i=='CHN' else 1.036**n)]:
  show(name,f);show(name,f,True)
 print('growth needed to break even 2028 vs 2027',bisec(False),bisec(False,True))
 print('growth needed to break even 2028 vs 2025',bisec(True),bisec(True,True))
 print('supported national rows',len(R))
if __name__=='__main__':main()
