from fractions import Fraction as F
from itertools import combinations
from digit import survival, trace
from bounds import RISK, show_bounds

def pp(v):
    return f"{100*float(v):+.2f}"

def check_km_extremes():
    # Exhaust all censor/event orders with no tied time for small risk sets.
    # Each order must lie between, and the two extreme orders attain, the formula.
    for n in range(2,10):
        for r in range(1,n):
            m=n-r
            for c in range(m+1):
                product=[]
                for locs in combinations(range(m), c):
                    s=F(1)
                    for i in range(m):
                        if i not in locs:
                            s*=F(n-i-1,n-i)
                    product.append(s)
                assert min(product)==F(r,n-c)
                assert max(product)==F(r+c,n)
    print("All small censor/event orderings attained the analytic KM extremes.")

def exact():
    print("\nRisk row + total censor count only; no image digitization involved.")
    for j in (2,3):
        rows=[RISK[k] for k in ("INV-A","INV-C")]
        bounds=[]
        for r,ct in rows:
            bounds.append((F(r[j],r[0]),F(min(r[0],r[j]+ct),r[0])))
        # Independent integer outcome enumeration of the extremal differences.
        brute=[F(a,rows[0][0][0])-F(c,rows[1][0][0])
               for a in range(rows[0][0][j],rows[0][0][j]+rows[0][1]+1)
               for c in range(rows[1][0][j],rows[1][0][j]+rows[1][1]+1)]
        low,high=bounds[0][0]-bounds[1][1],bounds[0][1]-bounds[1][0]
        assert (low,high)==(min(brute),max(brute)) and high<0
        print(f"INV at month {j*3}, A−C: [{pp(low)}, {pp(high)}] pp.")
    print("\nInitiation of subsequent therapy from published IPCW cohort totals:")
    a,n,c,m,full=118,217,115,209,242
    print("Included cohort, B−C:",pp(F(a,n)-F(c,m)),"pp.")
    print("Randomized arm, all assignments to missing:",pp(F(a-(c+full-m),full)),
          "to",pp(F(a+full-n-c,full)),"pp.")

def times():
    print("\nDigitized restricted mean months; experimental minus control.")
    print("Arm Horizon    OS    IRC-PFS after-IRC   INV-PFS after-INV")
    for v in (-1,0,1):
        print("Digitization variant:",v)
        for a in ("A","B"):
            for h in (12,18):
                d={}
                for k in ("OS","IRC","INV"):
                    trt=survival(k+"-"+a,True,h,v)
                    c=(survival(k+"-A",False,h,v)+survival(k+"-B",False,h,v))/2
                    d[k]=trt-c
                print(f" {a}     {h:2}    {d['OS']:+.3f}   {d['IRC']:+.3f}    {d['OS']-d['IRC']:+.3f}    {d['INV']:+.3f}    {d['OS']-d['INV']:+.3f}")
    med={"OS-A":(8.7,10.7),"OS-B":(10.9,10.7),"IRC-A":(3.4,4.2),
         "IRC-B":(5.5,4.2),"INV-A":(2.9,4.1),"INV-B":(5.5,4.1)}
    for k,(m1,m2) in med.items():
        for exp,target in ((True,m1),(False,m2)):
            t,y=trace(k,exp)
            found=t[next(j for j,z in enumerate(y) if z<=.5)]
            assert abs(found-target)<.13,(k,exp,found,target)
    print("Digitized medians within 0.13 month of the source labels.")

if __name__=="__main__":
    check_km_extremes()
    exact()
    times()
    for v in ((.07,.006),(.13,.012)):
        show_bounds(v)
