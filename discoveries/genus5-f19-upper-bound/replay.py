"""Reproduce the genus-five upper-bound checks; no downloaded data."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from collections import Counter
import argparse, subprocess as sp,sys
S=Path(__file__).resolve().parent
p=argparse.ArgumentParser()
p.add_argument("--smoke",action="store_true")
p.add_argument("--jobs",type=int,default=4)
p.add_argument("--out",type=Path,default=Path("genus5-replay"))
a=p.parse_args()
work=a.out.resolve();work.mkdir(exist_ok=False)
def run(args,stdout=None):
 return sp.run([str(x) for x in args],check=True,cwd=work,text=True,stdout=stdout)
def py(f,*args,stdout=None):
 return run([sys.executable,S/f,*args],stdout)
def evidence(c):
 v=c.split()
 assert len(v)%2==0
 return {k:int(n) for k,n in zip(v[::2],v[1::2])}
pout=work/"weil.out"
with pout.open("w") as f:py("weil.py",stdout=f)
assert pout.read_text().splitlines()==["Total real polynomials 14","not split by resultant-one x**3*(x**2 - 3*x - 2)","not split by resultant-one x**4*(x - 3)"]
py("lower.py")
exe=work/"packed"
run(["g++","-std=c++20","-O3",S/"packed.cpp","-o",exe])
r2=work/"r2.models"
with r2.open("w") as f:py("r2_models.py",stdout=f)
assert sum(1 for _ in r2.open())==573
with (work/"r2.out").open("w") as f:run([exe,2,r2,-1,0],stdout=f)
r=evidence((work/"r2.out").read_text().splitlines()[-1])
assert (r["MODELS"],r["BRANCHES"],r["BRANCH_KEPT"])==(573,49720,0)
print("r=2:",r,flush=True)
if not a.smoke:
 for rad in (2,3):
  with (work/f"cyclic-{rad}.out").open("w") as f:py("cyclic.py",rad,stdout=f)
  for l in (work/f"cyclic-{rad}.out").read_text().splitlines():
   w=l.split();assert w[2:4]==["175","1218"] and w[-1]=="17"
  assert len((work/f"cyclic-{rad}.out").read_text().splitlines())==2
 with (work/"r1.models").open("w") as f:run([exe,11,"count"],stdout=f)
 rows=(work/"r1.models").read_text().splitlines()
 assert len(rows)==68977
 chunks=[rows[i:i+10000] for i in range(0,len(rows),10000)]
 def test1(job):
  i,ls=job
  f=work/f"r1-{i}.data"
  f.write_text("".join(l+" 0 0\n" for l in ls))
  o=work/f"r1-{i}.out"
  with o.open("w") as h:run([exe,1,f,-1,0],stdout=h)
  d=evidence(o.read_text().splitlines()[-1])
  assert d["MODELS"]==len(ls) and not d["BRANCH_KEPT"]
  return d
 with ThreadPoolExecutor(a.jobs) as pool:
  tot=Counter()
  for d in pool.map(test1,enumerate(chunks)):tot.update(d)
 assert (tot["BRANCHES"],tot["INCONSISTENT"])==(1158990,298604)
 print("r=1:",tot,flush=True)
expect={(1,0):47045881,(1,1):447001030,(2,0):47045881,(2,1):447001030}
tasks=[(c,m,i,min(i+11,n)) for (c,m) in expect
       for n in [11 if a.smoke else (3610 if m else 361)] for i in range(0,n,11)]
def test0(j):
 c,m,i,e=j
 name=work/f"{c}-{'even' if m else 'odd'}-{i}-{e}.txt"
 with name.open("w") as f:run([exe,21,c,m,i,e,2],stdout=f)
 rows=[l for l in name.read_text().splitlines() if l.startswith("R0_CENSUS ")]
 assert len(rows)==1
 cb,ce,mode,s,stop,total,first,second,third,keep=map(int,rows[0].split()[1:])
 assert (cb,ce)==((1,14) if c==1 else (2,11)) and (mode,s,stop)==(m,i,e)
 total_ex=sum((130321 if not m or k//361 or k%19 else 68590)
              for k in range(i,e) if not (m and not k//361 and k%19>9))
 assert total==total_ex and total>=first>=second>=third>=keep==0
 return (c,m),(total,first,second,third,keep)
with ThreadPoolExecutor(a.jobs) as pool:
 totals={k:[0]*5 for k in expect}
 for k,v in pool.map(test0,tasks):totals[k]=[x+y for x,y in zip(totals[k],v)]
for k,v in totals.items():
 print("r=0",k,v,flush=True)
 if not a.smoke:assert v[0]==expect[k]
print("PASS", "smoke" if a.smoke else "exhaustive")
