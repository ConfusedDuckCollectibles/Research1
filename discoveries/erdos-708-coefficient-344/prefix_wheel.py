"""Exact uniform upper bound for pi(R)/R in the short-modulus variance."""
from fractions import Fraction as Q
from functools import lru_cache
from inspect import getsource
from math import gcd,isqrt,prod
LIMIT=32768
def wheel_const(ps):
    W=prod(ps);phi=prod(p-1 for p in ps)
    c,d=0,0
    for r in range(1,W+1):
        c+=gcd(r,W)==1
        d=max(d,W*c-phi*r)
    assert c==phi
    return Q(phi,W),len(ps)-1+Q(d,W)
@lru_cache(maxsize=1)
def lane_data():
    p=bytearray(b'\1')*(LIMIT+1)
    p[:2]=b'\0\0'
    for i in range(2,isqrt(LIMIT)+1):
        if p[i]:p[i*i::i]=b'\0'*((LIMIT-i*i)//i+1)
    cnt=[0]
    for x in range(1,LIMIT+1):cnt.append(cnt[-1]+p[x])
    wheels=list(map(wheel_const,((2,3,5,7,11,13),(2,3,5,7,11,13,17))))
    tail=min(a+b/(LIMIT+1) for a,b in wheels)
    suff=[Q(0)]*(LIMIT+2)
    suff[-1]=tail
    for i in range(LIMIT,0,-1):
        suff[i]=max(suff[i+1],Q(cnt[i],i))
    return suff,wheels
def upper_prime_fraction(R0):
    assert R0>=1
    s,w=lane_data()
    return s[R0] if R0<=LIMIT else min(a+b/R0 for a,b in w)
def install(s):
    if getattr(s,'_prime_wheel_mass',False):return
    orig=getsource(s.direct_short)
    needle='        error_mass = min(left, cap*(1+error)/2, cap*(Q(1,3)+2*error))'
    assert orig.count(needle)==1
    repl='''        assert error.numerator==1
        error_mass = min(left, cap*(1+error)/2, cap*(Q(1,3)+2*error),
                         cap*upper_prime_fraction(error.denominator))'''
    s.__dict__['upper_prime_fraction']=upper_prime_fraction
    exec(compile(orig.replace(needle,repl),'<certified prime wheel variance>','exec'),s.__dict__)
    old=getsource(s.cell)
    a="            peak_error = (Q(4,15)+3*err)**2/2"
    b="""            assert err.numerator==1
            peak_error=min(Q(4,15)+3*err,upper_prime_fraction(err.denominator))**2/2"""
    assert old.count(a)==1
    exec(compile(old.replace(a,b),'<certified prime wheel mark counts>','exec'),s.__dict__)
    s._prime_wheel_mass=True
if __name__=='__main__':
    s,w=lane_data()
    for x in [99,173,331,714,1000,32768,1000000]:
        print(x,str(upper_prime_fraction(x)),float(upper_prime_fraction(x)),float(Q(1,3)+Q(2,x)))
    for a,b in w:print('wheel density/defect threshold',str(a),str(b))
