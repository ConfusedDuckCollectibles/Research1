from fractions import Fraction as F


# jth Frobenius for an elliptic-type pair, as polynomial in its real trace.
def add(a,b):
 out=[0]*max(len(a),len(b))
 for j,v in enumerate(a):out[j]+=v
 for j,v in enumerate(b):out[j]+=v
 return out
def pairpower(n):
 a,b=[2],[0,1]
 for k in range(2,n+1):a,b=b,add([0]+b,[-25*x for x in a])
 return b
def pt(pol,n):
 # Newton sums of roots, pol starts monic descending.
 m=len(pol)-1
 pow=[m]
 for j in range(1,n+1):
  s=sum(pol[k]*pow[j-k] for k in range(1,min(j,m+1)))
  if j<=m:s+=j*pol[j]
  pow.append(-s)
 return sum(a*b for a,b in zip(pairpower(n),pow))
Q=25
def candi():
 for t2 in (-142,-138):
  e2=(16-(t2+150))//2
  for c in range(-8,9):
   # x^3+4x^2+e2*x+c
   disc=16*e2**2-4*e2**3-4*4**3*c-27*c*c+18*4*e2*c
   if disc>=0:yield t2,(1,4,e2,c)
def run(t2,pol):
 history={}
 for j in range(1,13):
  E=Q**j+1-pt((1,6),j)
  C=E-8*(-5)**j
  W=E-pt((1,-4),j)
  R=E-pt((1,8,12),j)
  D=W+C-E-pt(pol,j)
  # rational branch 3-cycle, and quadratic 4-cycle, residue type from t2
  bc,bw,br,bd=(2,2,1,4)
  b=1
  if j%2==0:
   bc+=2;bw+=2;br+=4;b+=2
   if t2==-142 or j%4==0:bd+=4
  even=F(W-bw,2)
  odd=E-b-even
  L=F(R-br-odd,3)
  d=even-L
  a=F(D-bd-2*d,8)
  c=L-a
  t=F(C-bc-4*a-d,2)
  q=odd-t
  vals=[a,t,c,d,q]
  for k,vs in history.items():
   if j%k:continue
   l=(j//k)%12
   for i,x in enumerate(vs):
    order=[1,2,2,3,4][i]
    jj=0 if l%order==0 else 2 if order==4 and l%4==2 else i
    vals[jj]-=k*x
  if any(v<0 or v%j for v in vals):return j,vals
  history[j]=[v//j for v in vals]
 return None
expected=[]
for t,p in candi():
 r=run(t,p)
 print(t,p,"survives through degree 12" if r is None else "fails in degree "+str(r[0]))
 if r is None:expected.append((t,p))
assert expected==[(-142,(1,4,4,0))]
