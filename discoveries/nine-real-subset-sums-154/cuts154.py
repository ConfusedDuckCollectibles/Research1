"""Exact reflection gates for near-critical Harper prefixes under M<154."""
from itertools import combinations
from collections import Counter
N=512
order=[sum(1<<j for j in m) for r in range(10) for m in combinations(range(9),r)]
hood=set()
found=[]
for k,m in enumerate(order,1):
    hood.add(m)
    hood.update(m^(1<<j) for j in range(9))
    h=len(hood)-k
    if h<145 or k+h>512: continue
    proof=True
    for q in range(h,154):
        for s in range(max(1,k-(q-h)),min(k,512-q)+1):
            B=abs(513-2*s-q)
            if q+B<162 or q-B<8:
                proof=False
        B=abs(513-2*k-q)
        if q+B<162 or 2*q-B<161:
            proof=False
    if proof:found.append((k,h))
from cut_config import CUTS
assert CUTS == found, "Configured Harper cuts differ from the derived list."
if __name__=='__main__':
    print("cuts",len(found),"histogram",Counter(d for k,d in found))
    print(found)
    print("new compared with D=148:",[(k,d) for k,d in found if d!=148])
    for d in range(1,10):
        g=d+143
        for r in range(1,513):
            upper=min((max(k+h-1,r+g) for k,h in found if k>=r),default=512)
            assert min(512,upper)==min(512,max(min((k+h-1 for k,h in found if k>=r),default=512),r+g))
            lower=max((min(k+1,r-g) for k,h in found if k+h<=r),default=1)
            assert max(1,lower)==max(1,min(max((k+1 for k,h in found if k+h<=r),default=1),r-g))
    print("All factored rank transfers reproduce.")
