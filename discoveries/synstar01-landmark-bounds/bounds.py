"""Independent replay via rational endpoints and integer allocation enumeration."""
from csv import reader
from fractions import Fraction as F
from pathlib import Path

def points(n,r,c,m,s,d):
    return F(r,n)-F(s+d,m), F(r+c,n)-F(s,m)

def exact(n,r,c,m,s,d):
    # All differences use common denominator n*m. No probability model.
    counts=[(r+i)*m-(s+j)*n for i in range(c+1) for j in range(d+1)]
    return (F(min(counts),n*m),F(max(counts),n*m)),sum(x<=0 for x in counts),len(counts)

def fmt(u):
    return f"{float(100*u):+.4f}"

def main():
    f=reader(Path(__file__).with_name("risk.csv").open())
    next(f)
    bounds={}
    old={}
    print("Assessor, Month, RD lower (pp), RD upper (pp), nonpositive allocations, total allocations")
    for assay,mt,*nums in f:
        t=int(mt);n,r,c,m,s,d=map(int,nums)
        assert 0<=r<=r+c<=n and 0<=s<=s+d<=m
        if assay in old:
            prev=old[assay]
            assert r<=prev[0] and c>=prev[1] and s<=prev[2] and d>=prev[3]
            assert r+c<=prev[0]+prev[1] and s+d<=prev[2]+prev[3]
        old[assay]=(r,c,s,d)
        lo_hi=points(n,r,c,m,s,d)
        check,no,nt=exact(n,r,c,m,s,d)
        assert check==lo_hi
        bounds[assay,t]=(lo_hi,no,nt)
        print(assay,t,*map(fmt,lo_hi),no,nt,sep=", ")
    assert {k[1] for k,b in bounds.items() if k[0]=="IRC" and b[0][0]>0}=={2,3,4,5}
    assert {k[1] for k,b in bounds.items() if k[0]=="Investigator" and b[0][0]>0}=={2,3,4,5}
    assert bounds["IRC",6][1:]==(1,2520)
    assert all(bounds[k,5][0][0]>F(1,10) for k in ("IRC","Investigator"))
    assert (199-126,200-65)==(73,135) and (199-121,200-72)==(78,128)
    print()
    for name,a,b in [("Treatment-related grade 3 or higher",129,66),("Treatment-emergent grade 3 or higher",136,87),("Treatment-related serious adverse event",51,18)]:
        q=points(199,a,2,200,b,8)
        assert q==exact(199,a,2,200,b,8)[0]
        print(name,*map(fmt,q),sep=", ")
    print("Month 6 IRC reverses only for SYS completion 0/59 and control completion 41/41.")

if __name__=="__main__":
    main()
