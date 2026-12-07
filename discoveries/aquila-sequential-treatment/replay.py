"""Aggregate-data checks for AQUILA; no patient records."""
from fractions import Fraction as F
from itertools import product, permutations

def count(n, pct10):
    return [k for k in range(n+1) if abs(1000*F(k,n)-pct10)<F(1,2)]

def contrasts(xs,ys):
    v=[a-b for a,b in product(xs,ys)]
    return min(v),max(v)

def report(label, interval):
    print(label, *(f"{100*float(x):+.4f} pp" for x in interval))

def arm(N,S,E,D0,D1):
    """Restrict only to time-order and overall counts.
    D0/D1 = deaths before ever starting or after starting.
    C0 = PFS2 deaths among nonstarters, C1 among starters.
    P = distinct progression-as-first-PFS2 events, all among starters.
    """
    rows=[]
    for C0,C1 in product(range(D0+1),range(D1+1)):
        P=E-C0-C1
        # P may include a later death, so only non-PFS2 D1 deaths
        # need to fit outside C1 and can overlap with P.
        if D0<=N-S and 0<=P and C1+P<=S and D1<=S:
            rows.append((F(C1+P,S),F(P,S)))
    return list(zip(*rows))

def main():
    assert count(193,332)==[64] and count(196,536)==[105]
    assert count(194,409)==[] and count(193,409)==[79] and count(196,592)==[116]
    E1=arm(194,64,25,6,9); E0=arm(196,105,38,6,20)
    E1s=arm(194,65,25,6,9)
    report("2024 ITT recorded PFS2 events", (F(25,194)-F(38,196),)*2)
    for j,label in enumerate(("2024 events among starters", "2024 progression-first among starters")):
        report(label,contrasts(E1[j],E0[j]))
        report(label+" with one extra possible early-arm starter outside safety population",
               contrasts(E1[j]+E1s[j],E0[j]))
    report("2024 under all six no-subsequent-treatment deaths counted in each arm",
           (F(19,64)-F(32,105),)*2)
    print("Under a complete split that counts all six pre-treatment deaths, "
          "observed PFS2 events among starters: 19/64 versus 32/105.")
    report("2026 first active-MM regimen use (ITT, one early-arm denominator unknown)",
           (F(79,194)-F(116,196), F(80,194)-F(116,196)))
    report("2026 any study drug or subsequent active-MM regimen (ITT)",
           (F(193,194)-F(116,196),1-F(116,196)))
    # Two different joint schedules; all four marginal clocks remain the same.
    def rate(S,T):
        d=[v-u for u,v in zip(S,T)]
        assert min(d)>0
        return F(sum(h>=30 for h in d),len(S))
    e=[rate([30,60],t) for t in permutations([65,90])]
    m=[rate([10,40],t) for t in permutations([45,70])]
    assert contrasts(e,m)==(F(-1,2),F(1,2))
    report("Identical synthetic margins, 30-month post-start difference",contrasts(e,m))

if __name__=="__main__":main()
