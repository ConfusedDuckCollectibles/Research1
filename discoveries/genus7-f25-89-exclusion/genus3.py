from itertools import product
from divisor import Field
F=Field(2)
assert len(F.P)==35
adds=F.add
mult=F.mul
squares=set(int(x) for x in mult.diagonal())
def roots(t):return 1 if t==0 else 2 if t in squares else 0
def count(a,b,c,d):
    n=roots(a)
    for x,y in F.P[1:]:
        v=adds[adds[mult[a,mult[x,x]],mult[b,y]],adds[mult[c,x],d]]
        n+=roots(v)
    return n
z=[count(a,b,c,d) for a,b,c,d in product(range(5),repeat=4) if a or b]
assert len(z)==600 and 53 not in z
print("Independent Python genus-three cover counts:",len(z),"eligible, none with 53 points")
