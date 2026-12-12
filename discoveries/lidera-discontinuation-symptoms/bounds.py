from fractions import Fraction as F
from itertools import product
nG,nS=2060,2074
aeG,aeS=110,171
pG,pS=33,82
def pc(x):return f'{float(100*x):.4f}'
A=F(aeS,nS)-F(aeG,nG)
P=F(pS,nS)-F(pG,nG)
R=F(aeS-pS,nS)-F(aeG-pG,nG)
assert A==P+R
print("Safety: arm event counts; SOC minus G percentage points")
for name,x,y,v in (
 ("AE discontinuation",aeG,aeS,A),("coded musculoskeletal pain",pG,pS,P),
 ("AE discontinuation without that code",aeG-pG,aeS-pS,R)):
 print(name,x,y,pc(v))
print("Fraction of observed risk difference in pain category (%)",pc(P/A))
print("PRO: G minus SOC percentage points; exact feasible ranges")
def audit(label, N, A, ev, modes):
 x,y=ev
 f=lambda a,b:F(a,N[0])-F(b,N[1])
 print(label,"reported item comparison",pc(F(x,A[0])-F(y,A[1])))
 for m,gap in modes:
  cand=[(f(x+i,y+j),i,j) for i,j in product(range(gap[0]+1),range(gap[1]+1))]
  lo,hi=min(cand),max(cand)
  lo0=f(x,y+gap[1])
  hi0=f(x+gap[0],y)
  assert lo[0]==lo0 and hi[0]==hi0
  first=min((i for z,i,j in cand if z>0 and not j),default=None)
  print(" ",m,"range",pc(lo0),pc(hi0),"first G-only added positive to reverse",first)
  # Completion scenarios are witnesses, not estimates or missingness probabilities.
  assert lo0<0<hi0 and first== (3 if label=="Severe joint pain" else 4)
N=(96,110)
aud=(
 ("Severe joint pain",(59,59),(17,22),[("all outside item unknown",(37,51)),("only survey noncompleters unknown",(28,45))]),
 ("Very much bothered",(68,65),(6,11),[("survey noncompleters unknown",(28,45))]))
for args in aud:audit(args[0],N,*args[1:])
print("Fraction represented by the symptom denominator, if nested in safety AE stops (%)",
      pc(F(59,110)),pc(F(59,171)))
print("Timing: printed cumulative percentages at months 6, 12, 18, 24")
def band(n):return F(2*n-1,20),F(2*n+1,20) # percentage points, n denotes tenths
for name,a in [('Giredestrant',(16,28,38,45)),('SOC',(28,48,60,71))]:
 L,H=band(a[0]); end0,end1=band(a[-1])
 edge=(L/end1,H/end0)
 assert edge[1]<F(1,2)
 m6min=L
 maxlater=max(band(a[j+1])[1]-band(a[j])[0] for j in range(3))
 assert m6min>maxlater
 print(name,'6-month share of 24-month cumulative percentage (rounding only)',pc(edge[0]),pc(edge[1]))
print('SOC minus G cumulative gap and pain-coded fraction, point estimates')
for t,g,s,pg,ps in ((6,16,28,6,15),(12,28,48,11,26),(18,38,60,14,31),(24,45,71,15,36)):
 print(t, f'{(s-g)/10:.1f}', f'{(ps-pg)/10:.1f}', pc(F(ps-pg,s-g)))
