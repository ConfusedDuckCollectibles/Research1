"""Aggregate sensitivity; no individual trial data or medical guidance."""
import json
from fractions import Fraction as F
from pathlib import Path

def main():
    a=json.loads(Path(__file__).with_name("inputs.json").read_text())
    l,h=map(F,a["late_height_sds"])
    n_l,n_h=a["late_height_observed"]
    for key in ("randomized","longitudinal_analysis","senior_followup_invited"):
        N_l,N_h=a[key]
        p_l,p_h=F(n_l,N_l),F(n_h,N_h)
        q_l,q_h=1-p_l,1-p_h
        d=l-h
        def full(shift_l,shift_h):
            return d+q_l*shift_l-q_h*shift_h
        s_h=d/q_h
        s_l=-d/q_l
        symmetric=d/(q_l+q_h)
        assert full(0,s_h)==full(s_l,0)==full(-symmetric,symmetric)==0
        small=F(1,10)
        lo,hi=full(-small,small),full(small,-small)
        # Alternative brute check of the two-variable sensitivity extrema.
        verts=[full(x,y) for x in (-small,small) for y in (-small,small)]
        assert (min(verts),max(verts))==(lo,hi)
        print(f"{key}: observed fractions {float(p_l):.4f}, {float(p_h):.4f}")
        print(f"  Null if only higher-arm missing mean shifts: {float(s_h):+.4f} SDS")
        print(f"  Null if only standard-arm missing mean shifts: {float(s_l):+.4f} SDS")
        print(f"  Null if shifts are equal and opposite: {float(symmetric):.4f} SDS each")
        print(f"  Range if each missing mean within 0.10 SDS of its observed mean: [{float(lo):+.4f}, {float(hi):+.4f}]")
    print(f"Complete-case standard-minus-higher displayed mean subtraction: {float(l-h):+.3f} SDS")
    rows=a["unadjusted_longitudinal_height_standard_minus_higher"]
    assert all(F(lo)<0<F(hi) for _,_,lo,hi in rows)
    print("Longitudinal visit-specific 95% intervals containing zero:",len(rows))
    events,total,pct=a["vitamin_level_prose"]
    rate=100*F(events,total)
    matching=[den for den in range(events,400) if abs(100*F(events,den)-F(pct))<=F(1,20)]
    print(f"Printed vitamin-level fraction {events}/{total} evaluates to {float(rate):.2f}%, not {pct}%.")
    print("Denominator compatible with that numerator and percentage rounding:",matching)
    assert matching==[240]

if __name__=="__main__":
    main()
