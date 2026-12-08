"""Validate a completed four-family scan, full histories or consecutive chart ranges."""
from pathlib import Path
import re,sys
from collections import defaultdict
from chart_counts import counts
root=Path(sys.argv[1] if len(sys.argv)>1 else "chunks")
r=re.compile(r"base ([02]) bundle ([01]) charts \[(\d+),(\d+)\) tested=(\d+) hits=(\d+) nonzero-model maximum=(\d+)")
out=defaultdict(list)
for f in root.glob("*.log"):
   text=f.read_text()
   found=list(r.finditer(text))
   if not found:continue
   assert len(re.findall(r'^HIT',text,flags=re.M))==sum(int(m.group(6)) for m in found)
   for m in found:
      a,b,L,R,q,n,v=map(int,m.groups())
      out[(a,b)].append((L,R,q,n))
unresolved=[]
for a,b in ((0,0),(0,1),(2,0),(2,1)):
   rows=sorted(out[(a,b)])
   with open(f"sym{a}{b}.txt") as stream:
      g=[[list(map(int,stream.readline().split())) for _ in range(6)] for _ in range(int(stream.readline()))]
   expected=counts(g)
   cursor=0
   for L,R,q,n in rows:
      assert L==cursor and L<R<=8012
      assert q==sum(expected[L:R]),(a,b,L,R,q,sum(expected[L:R]))
      cursor=R
   tested=sum(r[2] for r in rows)
   hits=sum(r[3] for r in rows)
   print(a,b,cursor,tested,hits)
   if cursor==8012:
      assert tested==[941609010,1882504950][b]
      assert hits==0
   else:unresolved.append((a,b))
if unresolved:
   print('incomplete',unresolved)
   if "--strict" in sys.argv:raise SystemExit(1)
else:print("Complete; all Burnside orbit totals match; no 162-point sections.")
