#!/usr/bin/env python3
"""Keep one representative of each inclusion-minimal nonzero Fourier-zero mask."""
from pathlib import Path

rows=[list(map(int,l.split())) for l in Path("census-reps.txt").read_text().splitlines()]
zero=[sum(1<<u for u in range(1,256) if
          sum(1-2*((u&x).bit_count()&1) for x in a)==0) for a in rows]
assert len(zero)==len(set(zero))==1788
keep=[]
for i in sorted(range(len(rows)),key=lambda j:zero[j].bit_count()):
    if not any(zero[i]&zero[j]==zero[j] for j in keep):
        keep.append(i)
assert len(keep)==606
Path("minimal-reps.txt").write_text("".join(" ".join(map(str,rows[i]))+"\n" for i in keep))
print("Minimal Fourier-zero masks:",len(keep))
