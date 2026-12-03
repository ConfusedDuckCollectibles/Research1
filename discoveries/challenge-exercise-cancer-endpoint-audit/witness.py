"""Construct two timing interpretations of the CHALLENGE DFS tables.
No patient records; all event times and cause assignments are synthetic."""
from fractions import Fraction as F
from functools import lru_cache

# Figure 2A annual numbers at risk and read-off survival fractions.
# The printed year-five values are constrained directly, not digitized.
r0=[445,378,336,301,278,254,229,190,159,119,58]
r1=[444,374,326,295,272,239,213,178,142,107,53]
s0=list(map(F,"1 .90120 .85620 .83907 .80907 .803 .78979 .78122 .76837 .75766 .72980".split()))
s1=list(map(F,"1 .88192 .81336 .78765 .76837 .739 .71909 .70409 .68696 .64839 .62911".split()))
risk_sets=[r0,r1]
target_survival=[s0,s1]
Ts=[93,131]
t5=[78,104]
def schedule(a):
 ns=risk_sets[a];ss=target_survival[a];goal=t5[a]
 # One year contains k censorings, d observed events, the remaining censorings, in that order.
 # This is a constructive search for one feasible schedule, not reconstruction of patients.
 tol=[F('.0015')]*11;tol[5]=F('.00049')
 valid=[]
 for j,(r,n) in enumerate(zip(ns,ns[1:])):
  lo0,hi0=ss[j]-tol[j],ss[j]+tol[j]
  l,h=ss[j+1]-tol[j+1],ss[j+1]+tol[j+1]
  valid.append([d for d in range(r-n+1) if F(n,n+d)*lo0<=h and F(r-d,r)*hi0>=l])
 @lru_cache(None)
 def dfs(j,s,number):
  if j==10:return () if number<=Ts[a] else None
  if j<5 and not (number+sum(min(x) for x in valid[j:5])<=goal<=number+sum(max(x) for x in valid[j:5])):return None
  if j==5 and number!=goal:return None
  if number+sum(min(x) for x in valid[j:])>Ts[a]: return None
  r,n=ns[j:j+2]
  cand=[]
  for d in valid[j]:
   if j==4 and number+d!=goal:continue
   for c in range(r-n-d+1):
    h=s*F(r-c-d,r-c)
    if abs(h-ss[j+1])<=tol[j+1]:
     cand.append((abs(h-ss[j+1]),d,c,h))
  for _,d,c,h in sorted(cand):
   later=dfs(j+1,h,number+d)
   if later is not None:return ((d,c,h),)+later
  return None
 result=dfs(0,F(1),0);assert result is not None
 w=[];prob=F(1);ne=0;print('group',a)
 for j,(d,c,h) in enumerate(result):
  n_minus=ns[j]-c
  assert h==prob*(1-F(d,n_minus)) and ns[j+1]<=n_minus-d
  if j<5:w += [prob/n_minus]*d
  prob=h;ne+=d
  print(j+1,'risk after',ns[j+1],'events',d,'censored before event',c,'survival',float(h))
 assert len(w)==goal and ne<=Ts[a]
 print("extra observed events beyond 10y:",Ts[a]-ne)
 return w
weights=[schedule(a) for a in range(2)]
# Select which outcome appears first for the one person with both recurrence and a new malignancy:
# make recurrence first in both arms. All events are mutually exclusive first events in this ledger.
full=[[65,22,6],[81,42,8]]
scenarios={
 'earlier split driven by recurrent colon cancer': [(50,22,6),(76,22,6)],
 'earlier split driven by new cancers': [(65,7,6),(65,33,6)],
 'early observed recurrence contrast can run the other way': [(65,7,6),(64,34,6)],
}
def cif(w,lengths,focus):
 idx=0; ans=[F(0)]*3
 # Deterministic assignments on exactly the same synthetic event schedule, with no changes to risk sets.
 order=sorted(range(3),key=lambda k:k!=focus)
 for k in order:
  ans[k]=sum(w[idx:idx+lengths[k]],F(0));idx+=lengths[k]
 assert idx==len(w) and sum(ans)==sum(w)
 return ans
for name,v in scenarios.items():
 assert all(y<=x for counts,totals in zip(v,full) for y,x in zip(counts,totals))
 c0=cif(weights[0],v[0],0);c1=cif(weights[1],v[1],0)
 gap=[float(100*(b-a)) for a,b in zip(c0,c1)]
 assert abs(sum(gap)-6.4)<.1
 print(name,v,'five-year CIF gaps (pp; control minus exercise)',gap)
