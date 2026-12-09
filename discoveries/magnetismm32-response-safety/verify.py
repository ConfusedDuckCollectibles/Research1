"""Recover the hidden treated denominators and bound joint response and harms."""
from fractions import Fraction as F
from itertools import product
def candidates(n,x):return [k for k in range(n+1) if abs(F(1000*k,n)-x)<F(1,2)]
def count(n,x):
    a=candidates(n,x)
    assert len(a)==1
    return a[0]
def den(cap,k,percent,others):
    return [n for n in range(1,cap+1) if k in candidates(n,percent) and all(candidates(n,x) for x in others)]
E=den(263,7,27,[729,698,478,212,8,39,20,12,267,902])
C=den(260,9,36,[669,181,16])
assert E==[255] and C==[248]
n0,n1=263,260
cr=(count(n0,426),count(n1,77))
mrd=(count(n0,266),count(n1,12))
print("Treated denominators",E,C,"CR",cr,"MRD CR",mrd)
assert cr==(112,20) and mrd==(70,3)
sev=(68,45); deaths=(7,9)
m=(n0-E[0],n1-C[0]);g3=(2,2)
def lo(a,b):return float(100*(F(a,n0)-F(b,n1)))
for k,h in [('grade 3/4 infection',68),('severe infection or fatal TEAE',75),
            ('plus severe CRS and ICANS',79),('any grade 3/4 TEAE',186)]:
   a=max(0,cr[0]-h-m[0])
   print(k,"worst active vs best control",a,cr[1],"pp",lo(a,cr[1]))
print('MRD CR, active max-overlap vs control best',max(0,mrd[0]-68-m[0]),mrd[1])
# Independent exact incidence/cross-count enumeration for infection-or-fatal-TEAE.
def good_counts(N,nt,k,x,y):
    for overlap in range(min(x,y)+1):
        total=x+y-overlap
        for missing in range(N-nt+1):
            h=total+missing
            for okay in range(max(0,k-h),min(k,N-h)+1):
                yield okay
a,b=list(good_counts(n0,255,112,68,7)),list(good_counts(n1,248,20,45,9))
assert min(a)==29 and max(a)==112 and min(b)==0 and max(b)==20
print("Observed count RD bounds for response without severe infection/fatal events",lo(min(a),max(b)),lo(max(a),min(b)))
# Denominator compatible with both longer-follow-up percentages, respecting that
# each count cannot exceed its published overall response count.
for arm,(cap,crk,mrdk,C,M) in enumerate([(263,614,417,*[112,70]),(260,116,16,*[20,3])]):
    options=[(n,k,j) for n in range(1,cap+1) for k,j in product(candidates(n,crk),candidates(n,mrdk)) if j<=min(k,M) and k<=C]
    print("longer observed follow-up",arm,options)
