"""Aggregate-only replay for supplementary Tables S13/S18; requires Poppler."""
import hashlib
import re
import subprocess
import sys
from fractions import Fraction as F
from pathlib import Path

pdf = Path(sys.argv[1])
assert hashlib.sha256(pdf.read_bytes()).hexdigest() == (
    "3b747670ceb9be6f0596030d22860f15a583e27d23a5eb49c857450dd0476569")
def get(a,b,mode):
    return subprocess.check_output(["pdftotext","-"+mode,"-f",str(a),"-l",str(b),str(pdf),"-"],text=True).replace("·",".")
text = get(46,47,"raw")
# Output order is fixed by the pinned publisher PDF; the dialysis mean may
# occupy its own line. Medians and SDs are not used.
s13={}
starts=list(re.finditer(r"^([0-9]+) months ",text,re.M))
for i,m in enumerate(starts):
    chunk=text[m.end():starts[i+1].start() if i+1<len(starts) else len(text)]
    month=int(m[1])
    vals=re.match(r"\S+ \([^)]*\) (\d+) \S+ \([^)]*\) (\d+)\s+",chunk)
    assert vals
    nR,nD=map(int,vals.groups())
    if month>=88:
        assert re.match(r"\.\. 0 \.\. 0",chunk[vals.end():])
        uR=uD=F(0);aR=aD=0
    else:
        a=re.match(r"([\d.]+)\s+\([^)]*\) (\d+)\s+([\d.]+)\s+\([^)]*\) (\d+)",chunk[vals.end():])
        assert a,month
        uR,aR,uD,aD=F(a[1]),int(a[2]),F(a[3]),int(a[4])
    s13[month]=((nR,aR,uR),(nD,aD,uD))
s18 = {}
for l in get(52,52,"layout").splitlines():
    m = re.match(r"^\s*(\d+)\s+(\d+)\s*\(\d+%\)\s+(\d+)\s*\(\d+%\)\s+(\d+)\s*\(\d+%\)", l)
    if m:
        t,r,d,n=map(int,m.groups())
        assert r+d==n
        s18[t]=(r,d)
assert len(s13)==len(s18)==23
tot=[0,0];only=[0,0];zrows=[0,0];higher=0;switch=[];as13=[];as18=[]
for m,rows in s13.items():
    a,b=[],[]
    for i, (n,live,u) in enumerate(rows):
        k=s18[m][i]
        assert 0<=live<=k<=n
        higher+=n>k
        tot[i]+=n;only[i]+=n-k;zrows[i]+=n-live
        a.append(F(live,n)*u)
        b.append(F(live,k)*u)
    delta=a[0]-a[1];counter=b[0]-b[1]
    as13.append(delta);as18.append(counter)
    if delta*counter<0:switch.append(m)
    print(m, *(q[0] for q in rows),*s18[m],*(q[1] for q in rows),
          f"{float(delta):+.6f}",f"{float(counter):+.6f}")
print("Total S13 rows, S13 minus S18, and S13 zero rows by arm:",tot,only,zrows)
print("Arm-visit cells with more rows in S13:",higher)
print("Disagreeing point contrast signs in the same-living-scores illustration:",switch)
print("Equal-visit-weight illustrative means:",float(sum(as13)/len(as13)),float(sum(as18)/len(as18)))
assert (tot,only,zrows,higher,switch)==([3765,3401],[1196,948],[2673,2386],39,[60,84])
assert [q[:2] for q in s13[92]]==[(157,0),(136,0)] and s18[92]==(6,4)
