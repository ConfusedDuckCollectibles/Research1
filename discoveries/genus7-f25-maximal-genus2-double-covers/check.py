from gen import *
def combine(bs,w):
 a=b=()
 for (A0,B0),c in zip(bs,w):
  a=Plus(a,Scal(A0,c));b=Plus(b,Scal(B0,c))
 return a,b

from collections import Counter
def normpair(a,b):
 z=inv((a or b)[-1])
 return Scal(a,z),Scal(b,z)
def sectionL(u,v):
 d=len(u)-1
 hu=gcd(u,F)
 k=(4+d)//2
 bmax=(d-1)//2
 bs=[((0,)*i+u,()) for i in range(k-d+1)]
 for j in range(bmax+1):
  b=(0,)*j+(1,)
  bs.append((rem(Dot(b,v),u),b))
 assert len(bs)==3,(u,v,bs)
 seen=set()
 for k in range(3):
  for t in product(range(25),repeat=2-k):
   w=(0,)*k+(1,)+t
   a,b=combine(bs,w)
   numerator=quo(Plus(Dot(a,a),Dot(F,Dot(b,b))),hu)
   cross=quo(Scal(Dot(a,b),2),hu)
   seen.add(normpair(numerator,cross))
 assert len(seen)==651
 return seen
def main():
 H=Counter(); C={}; tallies={}; rerun=Counter()
 for l in open('unmarked.out'):
  if not l.startswith('hit '):
   z=l.split()
   assert z[2]=='orbit' and z[4]=='count'
   tallies[int(z[0])]=int(z[5])
   continue
  i,k,tw,nn,*w=map(int,l.split()[1:])
  u,v=D[k]
  if k not in C:C[k]=(sectionL(u,v),bases(u,v))
  possible,(bs,evals)=C[k]
  qq=normpair(*combine(bs,w)) in possible
  chars=[]
  for z in evals:
   x=0
   for c,e in zip(z,w):x=A[x][M[c][e]]
   chars.append(0 if not x else 1 if power(x,12)==1 else -1)
  assert 46+tw*sum(chars)==nn
  H[nn,qq]+=1
  rerun[i,nn]+=1
 assert sum(tallies.values())==sum(H.values())
 assert len(tallies)==11
 for i in tallies:assert sum(rerun[i,n] for n in range(84,93))==tallies[i]
 assert sorted((n,s,k)for(n,s),k in H.items())==[(84,False,5),(88,True,1448),(89,True,458),(90,True,1998),(91,True,1994),(92,True,1263)]
 with open('alternative.out') as f:
  spans=set()
  for l in f:
   i,k,_,w,*cats=l.split()
   i=int(i); spans.add(i)
   assert len(cats)==9
   for j,n in enumerate(cats):assert int(n)==rerun[i,92-j]
  assert spans==set(tallies)
 print('Both scans agree on each of eleven orbit histograms.')
 print(sorted((n,s,k)for(n,s),k in H.items()))
 # Explicit witness, checked without the code for line-bundle evaluation.
 coeff=13
 def two(y):return 1 if not y else 2 if power(y,12)==1 else 0
 interior=0;branches=0
 for a in range(1,25):
  val=M[eta][M[A[1][M[coeff][power(a,4)]]][inv(a)]]
  cnt=sum(M[b][b]==Ev(F,a) for b in range(25))
  interior+=cnt*two(val)
  if not val:branches+=cnt
 assert branches==8 and coeff not in (0,4)
 atzero=two(M[eta][F[1]])
 atinfinity=two(M[coeff][inv(power(eta,2))])
 assert (interior,atzero,atinfinity)==(80,2,2)
 print('Explicit witness: 80 affine points away from x=0, two over x=0, two over infinity.')
if __name__=='__main__':main()
