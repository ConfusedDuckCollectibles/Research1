"""Independent elementary 84-point witness and genus census."""
from collections import Counter

def add(x,y):return (x%5+y%5)%5+5*((x//5+y//5)%5)
def mul(x,y):
    a,b=x%5,x//5;c,d=y%5,y//5
    return (a*c+2*b*d)%5+5*((a*d+b*c)%5)
def p5(x):
    r=1
    for _ in range(5):r=mul(r,x)
    return r
S={mul(x,x) for x in range(1,25)}
b=21 # 1 − u
assert b in S and p5(b) in S
rows=[]
for x in range(25):
    f=add(p5(x),x)
    bx=mul(b,x)
    g=add(p5(bx),bx)
    assert f in S or f==0
    assert g in S or g==0
    rows.append((f,g))
assert sum(f==0 for f,g in rows)==sum(g==0 for f,g in rows)==5
assert sum(f==g==0 for f,g in rows)==1
# At x=0 and infinity the ratios of leading coefficients are b and b^5.
# Both are squares, so each joint branch fiber has two rational points.
fiber=Counter(2 if f==0 or g==0 else 4 for f,g in rows)
fiber[2]+=1
n=sum(deg*mult for deg,mult in fiber.items())
branch_places=sum(f==0 or g==0 for f,g in rows)+1
genus=1+(-8+2*branch_places)//2
assert n==84 and genus==7
print("Witness:",dict(sorted(fiber.items())),"fiber histogram;",n,"points; genus",genus)
