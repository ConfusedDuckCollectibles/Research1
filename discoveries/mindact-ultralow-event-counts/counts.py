"""Exact aggregate-only reconstruction: enumerate possible KM risk-set sizes, not patients."""
from fractions import Fraction as F
from itertools import combinations
# Reported percentages expressed as integer tenths of a percent.
def band(x):return F(2*x-1,2000),F(2*x+1,2000)
def inband(s,x):
  lo,hi=band(x)
  return lo<=s<=hi
def km(rs):
  z=F(1)
  for r in rs:z*=F(r-1,r)
  return z
def ceil(x):return -(-x.numerator//x.denominator)
# At least two events without CT by year 5: n18 is the only one-event
# match for 94.4%, and then the next risk set <=17 drives survival too low.
r1=[r for r in range(2,89) if inband(km([r]),944)]
assert r1==[18] and band(944)[1]*F(16,17)<band(913)[0]
# With CT the first event after year 5 needed risk >=41. Before that,
# <=2 events cannot give enough drop at risk >=42.
assert band(936)[1]*F(39,40)<band(914)[0]
assert km([43,42])>band(936)[1]
min_no=ceil(F(2)/(1-band(944)[0]))
min_ct=ceil(F(3)/(1-band(936)[0]))
bounds={'no':(min_no,88-min_ct),'ct':(min_ct,88-min_no)}
assert bounds=={'no':(36,41),'ct':(47,52)}
def enumerate_histories(n,at5,at8):
  lo,_=band(at8)
  maxevents=int(n*(1-lo))
  out=[]
  for e in range(1,maxevents+1):
    for r0 in combinations(range(2,n+1),e):
      rs=r0[::-1]
      if not inband(km(rs),at8):continue
      for k in range(1,e):
        if inband(km(rs[:k]),at5):out.append((rs,k))
  return out
A=enumerate_histories(41,944,913)
B=enumerate_histories(52,936,914)
out=[]
for n in range(36,42):
  a=[x for x in A if x[0][0]<=n]
  b=[x for x in B if x[0][0]<=88-n]
  ms=[(k,len(x)) for x,k in a]; ts=[(k,len(x)) for x,k in b]
  if not a or not b:continue
  assert set(ms)=={(2,3)} and set(ts)=={(3,4)}
  print(f"No CT n={n}, CT n={88-n}; marginal histories {len(a)}, {len(b)}; events {set(ms)}, {set(ts)}")
  out.append(n)
assert out
# Breast cancer-specific survival at year 8: the KM deficit is positive
# and only one event is possible from the n and survival bounds.
assert 41*(1-band(970)[0])<2 and 52*(1-band(979)[0])<2
print("DMFI 5y: no CT 2, CT 3; 8y: no CT 3, CT 4. BCSS 8y: one each.")
# Older rows and all-age pooled curves force the remaining DMFI counts.
# Older no-CT n <= 85, same 97.4% at both times: zero late events.
lo,hi=band(974)
assert lo*F(84,85)<lo and hi*F(84,85)<lo
assert int(85*(1-lo))==2
# One older event would have occurred at risk 38 or 39.
assert [r for r in range(2,86) if inband(km([r]),974)]==[38,39]
# The sole late no-CT event (younger) in the pooled curve forces r>=88.
ratio=band(964)[1]/(band(964)[1]-band(954)[0])
assert ceil(ratio)==88 and 88-(41-2)>39-1
# In older CT, n <= 70; estimates after five and eight years require 1 then 2.
assert int(70*(1-band(985)[0]))==1
assert int(70*(1-band(970)[0]))==2
assert band(985)[0]>band(970)[1]
print("Older DMFI by 5y/8y: no CT 2/2, CT 1/2. All ages by 8y: no CT 5, CT 6.")
