"""Direct check of a 174-point branched double cover without the search."""
p=101
squares={i*i%p for i in range(1,p)}
def chi(x):
    return 0 if x%p==0 else 1 if x%p in squares else -1
def f(x):
    return ((x**3+x+1)*(x**3+3*x*x+5*x+33))%p
def a(x):
    return (15+48*x+63*x*x+41*x**3-x**4)%p
def b(x):
    return (x+8)%p
for x in range(p):
    assert (a(x)**2-b(x)**2*f(x)-23*(x-20)*(x-2)*(x+22)**2*(x-33)**2)%p==0
assert all(f(x)!=0 for x in range(p))
tot=0; branch=[]
for x in range(p):
    for y in range(p):
        if (y*y-f(x))%p: continue
        h=(a(x)+b(x)*y)%p
        if h: tot+=1+chi(h);continue
        if x in (2,20):
            tot+=1;branch.append((x,y));continue
        assert x in (33,79)
        other=79 if x==33 else 33
        v=23*(x-20)*(x-2)*(x-other)**2
        conjugate=(a(x)-b(x)*y)%p
        tot+=1+chi(v*pow(conjugate,-1,p))
# At the minus-infinity point leading term is -2*x^4; at plus-infinity it is
# (23/-2)*x^2 by the degree-six norm. Both pole orders are even.
tot+=2+chi(-2)+chi(23*pow(-2,-1,p))
assert len(branch)==2 and tot==174
print(branch,tot)
