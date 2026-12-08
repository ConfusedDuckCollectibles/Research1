"""A 60-day witness for grouping in the publicly released pairing helper."""
from bisect import bisect_right
from pathlib import Path
import argparse
p=argparse.ArgumentParser()
p.add_argument("source",type=Path)
a=p.parse_args()
helper=(a.source/"code/pair_swing_stages.m").read_text()
assert "next = discretize(initial,[-Inf;bx;Inf]);" in helper
assert "start = start([diff(start) > maximumDays;true]);" in helper

dry_stages=[(1,15),(31,45)]
wet_stages=[(16,30),(46,60)]

def days(stages):
    return [x for a,b in stages for x in range(a,b+1)]

def replay(initial,final,cutoff):
    # MATLAB discretize's default left-inclusive bins select the next
    # strictly later final day for these nonoverlapping input lists.
    valid=[]
    for day in initial:
        j=bisect_right(final,day)
        if j<len(final) and final[j]-day<=cutoff:
            valid.append(day)
    kept=[day for j,day in enumerate(valid) if j+1==len(valid) or valid[j+1]-day>cutoff]
    return [(day,final[bisect_right(final,day)]) for day in kept]

def transitions_by_run(initial,final,cutoff):
    result=[]
    for _s,end in initial:
        for start,_e in final:
            if start>end:
                if start-end<=cutoff:
                    result.append((end,start))
                break
    return result

d2p=replay(days(dry_stages),days(wet_stages),20)
p2d=replay(days(wet_stages),days(dry_stages),20)
assert d2p==[(45,46)] and p2d==[(30,31)]
alt=transitions_by_run(dry_stages,wet_stages,20)
assert alt==[(15,16),(45,46)]
print("Distinct dry-to-wet boundaries:",alt)
print("Public helper's day-grouping rule:",d2p,"and wet-to-dry",p2d)
