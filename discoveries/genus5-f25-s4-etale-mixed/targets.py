from etale import solve_general
from ast import literal_eval
import re
from collections import defaultdict
from contextlib import redirect_stdout
with open("profiles.txt","w") as out, redirect_stdout(out):
    _,n,_=solve_general((0,0,4,0),True)
assert n==262
s=defaultdict(set)
for line in open("profiles.txt"):
    if not line.startswith("profile "):continue
    _,_,rt,_,rb2=line.split()[:5]
    z=re.findall(r"\(([^()]*)\)",line)
    p1=literal_eval("("+z[2]+")")[1]
    p2=literal_eval("("+z[3]+")")[1]
    s[int(rt),int(rb2)].add((32-2*p1,640-2*p2))
assert set(s)=={(0,0),(1,1),(0,4),(2,4),(4,4)}
with open("high-targets.txt","w") as out:
    for key in [(0,0),(1,1)]:
        for n1,n2 in sorted(s[key]):print(key[0],n1,n2,file=out)
for key in sorted(s):print(key,len(s[key]))
