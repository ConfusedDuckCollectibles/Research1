from fractions import Fraction
from pathlib import Path
import re
p=101
chi={x*x%p for x in range(1,p)}
def S(v):return 1 if v%p in chi else 0 if v%p==0 else -1
assert -16*(4*(-860)**3+27*(Fraction(38829,4))**2)==-43**3
assert [x for x in range(p) if (x*x-x+11)%p==0]==[10,92]
Y=lambda x:(x**3+9*x*x+78*x+79)%p
X=lambda x:(x**3+x+14)%p
assert sum((1+S(X(x)))*(1+S(Y(x))) for x in range(p))+2==176
assert 102+sum(S(x**3-860*x+9707+pow(4,-1,p)) for x in range(p))==83
a={int(k):(int(x),int(y)) for k,x,y in re.findall(
    r'class (\d+).*?integral coords (-?\d+) (-?\d+)',Path('swift.txt').read_text(),re.S)}
b={int(k):tuple(map(int,(x,y,u,v))) for k,x,y,u,v in re.findall(
    r'^(\d+) (-?\d+) (-?\d+) (\d+) (\d+)$',Path('independent.txt').read_text(),re.M)}
assert set(a)==set(b)=={15,17,24,25,28,29}
for k,(x,y) in a.items():
    u=(x+10*y)%p; v=(x+92*y)%p
    assert u and v and b[k]==(x,y,u,v)
print('Lower witness has 176 points; both embeddings exclude all six remaining Jacobians.')
