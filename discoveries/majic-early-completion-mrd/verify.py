"""MAJIC ASH 540: exact constraints on two-timepoint composite counts."""
from fractions import Fraction as F

def rounded(n, tenths):
    return [k for k in range(n+1) if (2*tenths-1)*n <= 2000*k < (2*tenths+1)*n]

def n_of(n, tenths):
    (k,) = rounded(n, tenths)
    return k

# Arm A=AV, arm B=VO. MRD denominator as stated by ASH press release.
# Stopping and infection non-ITT counts use the treated-denominator
# reconstruction; stopping percentages cannot use randomized denominators.
A = dict(rand=306, treated=305, stop=220, m5=382, m4=516, inf=82)
B = dict(rand=301, treated=296, stop=818, m5=542, m4=691, inf=105)
assert rounded(A["rand"], A["stop"]) == rounded(B["rand"], B["stop"]) == []
assert max(k for d in range(1,307) for k in rounded(d,220)) == 67

def bound(arm, threshold, exclude_infection):
    N, T = arm["rand"], arm["treated"]
    S, M, I = n_of(T, arm["stop"]), n_of(N, arm[threshold]), n_of(T, arm["inf"])
    if not exclude_infection:
        I = 0
    lo, hi = max(0, S-I+M-N), min(S,M)
    # Enumerate latent overlaps independently. j = patients with a qualifying
    # stop and an observed severe infection. An untreated patient is neither.
    # k = MRD-negative among those with a qualifying, infection-free stop.
    witnessed = set()
    for j in range(min(S,I)+1):
        if S+I-j > T:
            continue
        for k in range(S-j+1):
            if 0 <= M-k <= N-(S-j):
                witnessed.add(k)
    assert witnessed == set(range(lo,hi+1))
    assert N >= T and S + I <= T
    return N,lo,hi

print("stop counts (AV, VO):", *(n_of(x["treated"],x["stop"]) for x in (A,B)))
for k in ("m5","m4"):
    print(k, "MRD counts (AV, VO):",*(n_of(x["rand"], x[k]) for x in (A,B)))
    for exclude in (False, True):
        a,lo_a,hi_a=bound(A,k,exclude)
        b,lo_b,hi_b=bound(B,k,exclude)
        lo,hi=F(lo_b,b)-F(hi_a,a), F(hi_b,b)-F(lo_a,a)
        print(k, exclude, (lo_a,hi_a,a), (lo_b,hi_b,b), f"{float(lo)*100:.3f}..{float(hi)*100:.3f} pp")
        s_req=next(s for s in range(b+1) if F(max(0,s-n_of(B["treated"],B["inf"])*exclude+n_of(b,B[k])-b),b)>F(hi_a,a))
        print("  VO documented stopping count required:", s_req)
print("Recorded severe infections (AV, VO):", *(n_of(x["treated"],x["inf"]) for x in (A,B)))
