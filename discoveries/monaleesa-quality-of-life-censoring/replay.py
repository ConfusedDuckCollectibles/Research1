"""Count-only censoring sensitivity, not a refit of the MONALEESA Cox model."""
import csv
from fractions import Fraction as F
from pathlib import Path

TOTAL = (287,249)  # Fig. 1A events over all published follow-up.
N = (819,709)      # Fig. 1A starting risk sets.
def pct(z):
    return f"{float(100*z):.3f}"

def arm(n, r, total):
    # E_t of the total E observed at this landmark: at least E-r,
    # at most both E and n-r. At the month boundary use t-minus.
    lo=max(0,total-r)
    hi=min(total,n-r)
    return lo,hi

def main():
    with Path(__file__).with_name("inputs.csv").open() as f:
        data = list(csv.DictReader(f))
    print("month,min_censored_ribo,min_censored_control,rd_outer_lo_pp,rd_outer_hi_pp,"
          "both_signs_for_every_count_pair,ribo_missing_fraction_sufficient_pct,"
          "control_missing_fraction_sufficient_pct")
    for row in data[1:]:
        m = int(row["month"])
        r = (int(row["ribo_at_risk"]),int(row["control_at_risk"]))
        nt,nc=N
        hi_t,hi_c=F(nt-r[0],nt),F(nc-r[1],nc)
        (a,b),(c,d)=(arm(n,J,E) for n,J,E in zip(N,r,TOTAL))
        lower = F(a,nt)-hi_c
        upper = hi_t-F(c,nc)
        both = F(b,nt)<hi_c and F(d,nc)<hi_t
        if both:
            # To make the arm assigned hidden events look worse, set the
            # other arm's hidden rate to zero; use extremal observed counts.
            t_threshold=(F(d,nc)-F(a,nt))/(hi_t-F(a,nt))
            c_threshold=(F(b,nt)-F(c,nc))/(hi_c-F(c,nc))
            # Independent extremization across possible own event counts.
            assert t_threshold == max((F(d,nc)-F(j,nt))/(hi_t-F(j,nt)) for j in range(a,b+1))
            assert c_threshold == max((F(b,nt)-F(j,nc))/(hi_c-F(j,nc)) for j in range(c,d+1))
            assert 0<=t_threshold<1 and 0<=c_threshold<1
            x,y=pct(t_threshold),pct(c_threshold)
        else:
            x=y="NA"
        print(m,nt-r[0]-b,nc-r[1]-d,pct(lower),pct(upper),str(both).lower(),x,y,sep=",")
if __name__=="__main__":
    main()
