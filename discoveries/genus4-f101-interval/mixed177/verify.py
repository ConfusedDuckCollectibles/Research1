from sympy import Poly
from sympy.abc import x
p=101
def qmul(a,b):return ((a[0]*b[0]+2*a[1]*b[1])%p,(a[0]*b[1]+a[1]*b[0])%p)
def qevaluate(f,z):
 t=(0,0)
 for a in f[::-1]:
    t=qmul(t,z);t=((t[0]+a)%p,t[1])
 return t
def chi(x):return 0 if x==0 else 1 if pow(int(x),50,p)==1 else -1
squares={qmul((a,b),(a,b)) for a in range(p) for b in range(p)}-{(0,0)}
for row in open('models.txt'):
 f=list(map(int,row.split()))
 polys=Poly.from_list(f[::-1],x,modulus=p)
 assert f[-1]==1 and polys.degree()==5 and polys.gcd(polys.diff()).degree()==0
 n1=102+sum(chi(int(polys.eval(t))%p) for t in range(p))
 n2=1+sum(1 if (y:=qevaluate(f,(a,b)))==(0,0) else 2 if y in squares else 0
          for a in range(p) for b in range(p))
 assert (n1,n2)==(139,9917)
 print('base points:',n1,n2)
# A lower-bound witness from the first listed base, checked separately.
f=[int(c) for c in open('models.txt').readline().split()]
f=Poly.from_list(f[::-1],x,modulus=p)
t=next(t for t in range(p) if chi(int(f.eval(t))%p)==1)
F=Poly(sum(int(f.nth(j))*x**(6-j)*(1+t*x)**j for j in range(6)),x,modulus=p)
F*=pow(int(f.eval(t))%p,99,p)
line=open('cover-out.txt').readline().split(' TARGET ')[1]
sc=int(line.split(' A ')[0]); a,b=line.split(' A ')[1].split(' B ')
A=Poly.from_list(list(map(int,a.split()))[::-1],x,modulus=p)
B=Poly.from_list(list(map(int,b.split()))[::-1],x,modulus=p)
norm=A*A-F*B*B
print('witness polynomial F:',F.as_expr())
print('witness numerator A, B:',A.as_expr(),B.as_expr())
print('witness norm factorization:',norm.factor_list())
def strip(pol,x0):
    if pol.is_zero:return 99,pol
    a=Poly(x-x0,x,modulus=p); order=0
    while int(pol.eval(x0))%p==0:
       pol=pol.exquo(a);order+=1
    return order,pol
def loc(A,B,F,x0,y):
    ka,a=strip(A,x0);kb,b=strip(B,x0)
    if not y:
        va,vb=2*ka,2*kb+1
        if vb<va:return vb,0
        lead=int(a.eval(x0))*pow(int(F.diff().eval(x0))%p,-ka,p)%p
        return va,chi(lead)
    m=min(ka,kb);div=Poly((x-x0)**m,x,modulus=p)
    A=A.exquo(div);B=B.exquo(div)
    v=(int(A.eval(x0))+y*int(B.eval(x0)))%p
    if v:return m,chi(v) if m%2==0 else 0
    u=(int(A.eval(x0))-y*int(B.eval(x0)))%p;assert u
    k,q=strip(A*A-F*B*B,x0)
    return m+k,chi(int(q.eval(x0))*pow(u,99,p)%p) if (m+k)%2==0 else 0
assert all(z.degree()==1 for z,k in norm.factor_list()[1])
total,branch=0,[]
for x0 in range(p):
 for y in range(p):
   if (y*y-int(F.eval(x0)))%p:continue
   k,con=loc(A,B,F,x0,y)
   total+=con
   if k%2:branch.append((x0,y))
rev=lambda a,m:Poly(sum(int(a.nth(j))*x**(m-j) for j in range(m+1)),x,modulus=p)
for y in (1,p-1):
 k,con=loc(rev(A,4),rev(B,1),rev(F,6),0,y)
 total+=con
 if k%2:branch.append(('infinity',y))
assert len(branch)==2 and sc==total and abs(total)==37
print('Branch points:',branch)
print('Smooth cover of genus four; appropriate twist has',139+abs(total),'points.')
