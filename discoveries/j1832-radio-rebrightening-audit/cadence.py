import re,math,numpy as np
raw=open('main.tex').read()
rows=[(m[1],float(m[2]),int(m[3])) for m in re.finditer(r'SB(\d+)\s*&[^&\n]*&\s*(\d+\.\d+)\s*&\s*(\d+)\s*&',raw)]
assert len(rows)==35
# An intentionally idealized complete check: deem ANY intersection with these visits discoverable, even short observations.
first,last=60343.89,60385.11 
late=[(a,a+d/86400) for _,a,d in rows if a>last]
def missed(T):
 if T<=last-first:return False
 for a,b in late:
  k=max(1,math.ceil((a-last)/T))
  if first+k*T<=b and last+k*T>=a:return False
 return True
intervals=[]
x=None
for T in np.arange(45,666,.01):
 if missed(T):
  if x is None:x=T
 else:
  if x is not None:intervals.append([x,T-.01])
  x=None
if x is not None:intervals.append([x,665.99])
horizon=max(a+d/86400 for _,a,d in rows)
print('first and last assumed bright',first,last,'followup last',horizon, 'postbright obs',len(late),'days of exposure',sum(b-a for a,b in late))
print('cadence-compatible beat intervals (0.01-day grid)',intervals)
for T in [120,150,200,330,360,400,525,610,665]:
 print(T,missed(T), 'full bright recurrences', [(round(first+T*k,4),round(last+T*k,4)) for k in range(1,1+math.ceil((horizon-first)/T)) if first+T*k<horizon])
# Eq. 150 seconds shift may be punctuated by one or more whole turns; the 610d witness is single-turn compatible.
P=2656.25325; r=150/37.595413760
print('bound',r,P/r, 'P_orb delta for 610 days',1/(1/P-1/(610*86400))-P)
Tm=610
print('witness local phase shift',P/Tm*37.59541376,'by 14-15',P/Tm*2.67458432)
