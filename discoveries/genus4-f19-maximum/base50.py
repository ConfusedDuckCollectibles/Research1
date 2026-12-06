import itertools
p=19
mul=lambda a,b: ((a%p*(b%p)+2*(a//p)*(b//p))%p)+p*((a%p*(b//p)+(a//p)*(b%p))%p)
add=lambda a,b:((a%p+b%p)%p)+p*((a//p+b//p)%p)
sq1={x*x%p for x in range(1,p)}
sq2={mul(x,x) for x in range(1,p*p)}
chi1=[0]+[1 if x in sq1 else -1 for x in range(1,p)]
chi2=[0]+[1 if x in sq2 else -1 for x in range(1,p*p)]
xs=[(x,x*x%p,x*x*x%p,pow(x,5,p)) for x in range(p)]
def n2(coeff):
 n=p*p+1
 for x in range(p*p):
  s=0
  for c in coeff[::-1]:s=add(mul(s,x),c)
  n+=chi2[s]
 return n
if __name__=='__main__':
 z=[]
 for L in (1,2):
  for a,b,c,d in itertools.product(range(p),repeat=4):
   if sum(chi1[(a+b*x+c*x2+d*x3+L*x5)%p] for x,x2,x3,x5 in xs)==15:
    n=n2([a,b,c,d,0,L])
    if n==323:z.append([a,b,c,d,0,L])
 print(z)
