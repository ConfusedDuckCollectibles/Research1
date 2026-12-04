from fractions import Fraction as F
C=dict(n=2710,P=646,H=483,R=208,B=133,pp=2138,pP=480,pH=359)
A=dict(n=2728,P=739,H=523,R=277,B=190,pp=2041,pP=577,pH=417)
def intervals(d,min_overlap=0):
 n,p,h,r,b=(d[k] for k in ('n','P','H','R','B'))
 possible=[]
 for x in range(min_overlap,min(h,b)+1):
  o=h+b-x
  y=o+r-p
  if 0<=y<=min(o,r) and p<=n: possible.append(o)
 assert min(possible)==max(h,b,p-r)
 assert max(possible)==min(p,h+b-min_overlap)
 return min(possible),max(possible)
pc=lambda q:round(100*float(q),6)
for key in ('P','H'):
 print(key,'raw advantage points',pc(F(A[key],A['n'])-F(C[key],C['n'])))
print('primary-only observed counts',C['P']-C['H'],A['P']-A['H'])
for x,y in [(0,0)]:
 c0,c1=intervals(C,x);a0,a1=intervals(A,y)
 print('No readmission overlap minima',x,y,'arm possibilities', (c0,c1),(a0,a1),'RD bounds',
       pc(F(a0,A['n'])-F(c1,C['n'])),pc(F(a1,A['n'])-F(c0,C['n'])))
assert 506-146==360 and 418-99==319
assert 2710-2652<152 and 2710-2552>=152
print('Late count risk imbalance, using two-year landmark risk sets:',pc(F(360,2554)-F(319,2575)),
      'instead of printed',pc(F(260,2554)-F(319,2575)))
