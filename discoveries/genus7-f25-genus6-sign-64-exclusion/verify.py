"""Check full lift results and reproduce a fixed sample with the scalar checker."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
import re
import subprocess
import sys
orbit=Path(sys.argv[1]).read_bytes()
lines=orbit.splitlines()
assert len(lines)==11441
assert len(set(lines))==len(lines)
for l in lines:
 a,_,b=l.partition(b'; ')
 n=tuple(map(int,a.split()))
 assert len(n)==6 and n[0]==64 and n[3]==0
 assert re.fullmatch(rb"candidate N 64 A(?: \d+){6} B(?: \d+){4}",b)
print('matched orbit list sha256',sha256(orbit).hexdigest())
def load(s,cap,expected):
 a={}
 for l in s.splitlines():
  q=re.fullmatch(rb"candidate (\d+) relations (\d+) branches (\d+) min-consistent-rank (\d+) survivors (\d+)",l)
  assert q,l
  i,r,b,k,u=map(int,q.groups())
  assert i not in a and 0<r<=cap and b==32 and 0<=k<=b and u==0,l
  a[i]=(r,b,k,u)
 assert sorted(a)==list(range(expected))
 return a
sample_indices=[i*len(lines)//192 for i in range(192)]
sample=b"\n".join(lines[i] for i in sample_indices)+b"\n"
for path,cap,stride in zip(sys.argv[2:],[170,125],[4591,5713]):
 a=load(Path(path).read_bytes(),cap,len(lines))
 assert all(r==cap for r,*_ in a.values())
 digest=sha256(''.join(f"{i} {v[0]} {v[1]} {v[2]} {v[3]}\n" for i,v in sorted(a.items())).encode()).hexdigest()
 print(f'ray cap {cap}: orbit rows {len(a)}, proposed total places {sum(v[1] for v in a.values())}, surviving lifts 0')
 print('canonical relation-results sha256',digest)
 if Path("./ray6").is_file():
  b=load(subprocess.check_output(["./ray6",str(stride),str(cap)],input=sample),cap,len(sample_indices))
  assert all(b[j]==a[i] for j,i in enumerate(sample_indices))
  print(f"scalar replay agrees on all {len(sample_indices)} spaced representatives at cap {cap}")
