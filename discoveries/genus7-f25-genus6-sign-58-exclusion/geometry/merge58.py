"""Require full disjoint coverage before emitting a monolithic census."""
import re,sys
from pathlib import Path
from checkpoint58 import open_data
root=Path(sys.argv[1]); rows=[]
for p in sorted(root.glob("*.out*")):
    m=re.fullmatch(r"(\d{4})-(\d{4})\.out(?:\.gz)?",p.name)
    if not m:continue
    rows.append((*map(int,m.groups()),p))
end=0; total_raw=0; total_smooth=0
for lo,hi,p in rows:
    if lo!=end or lo>=hi or hi>5601:
        raise RuntimeError(f"First discontinuity/overlap at [{end},{lo})")
    end=hi
    smooth=0
    with open_data(p) as f:
        for line in f:
            if line.startswith("candidate N 58 A "):
                smooth+=1
                if len(sys.argv)>2 and sys.argv[2]=="--emit":print(line,end="")
            else:
                m=re.fullmatch(r"tasks (\d+) frames (\d+) raw (\d+) smooth (\d+)\n",line)
                a,b,c,d=map(int,m.groups())
                assert a==hi-lo and b>0 and c>=d==smooth and not f.read()
                total_raw+=c;total_smooth+=d
                break
        else:raise RuntimeError(f"Missing completed range footer: {p}")
if len(sys.argv)>2 and sys.argv[2]=="--emit":
    assert end==5601
    print(f"tasks 5601 frames 1 raw {total_raw} smooth {total_smooth}")
else:print(f"{root}: {end}/5601 normalized B tasks verified, {total_raw} raw, {total_smooth} smooth")
