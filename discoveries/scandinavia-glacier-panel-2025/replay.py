"""Matched 12-glacier replay; Python standard library only.
Run from a directory holding the source ZIP, NVE pdftotext extracts, and four CSVs listed in README.
"""
from fractions import Fraction as F
import csv, io
from itertools import product
from pathlib import Path
import re, zipfile

# Wang and Hughes Fig. 1 order; first six south, last six north.
IDS=(317,290,2296,302,300,299,298,342,334,332,1461,323)
NO_NVE={2078:317,2297:290,2968:2296,2636:302,2768:300,2743:299,1094:298,54:323}
SWE={342:'rivgojiehkki',334:'rabot',332:'storglaciaren',1461:'marma'}
SOUTH,NORTH=IDS[:6],IDS[6:]

def average(a):
    a=list(a); return sum(a)/len(a)

def wgms():
    out={}
    with zipfile.ZipFile("wgms.zip") as z:
        with io.TextIOWrapper(z.open("data/mass_balance.csv"),encoding="utf-8") as f:
            for d in csv.DictReader(f):
                i,y=int(d['glacier_id']),int(d['year'])
                if i not in IDS or not d['annual_balance']: continue
                assert (i,y) not in out
                trip=tuple(F(d[k]) if d[k] else None for k in ('winter_balance','summer_balance','annual_balance'))
                out[i,y]=trip
    return out

def read_nve(path,year):
    txt=Path(path).read_text().replace('−','-')
    start=txt.index('Summary of results from mass balance measurements performed in Norway in '+str(year))
    stop=txt.index('Contribution from calving',start)
    out={}
    for l in txt[start:stop].splitlines():
        r=l.strip().split()
        if not r: continue
        if len(r)>2 and r[1].isdigit() and int(r[1]) in NO_NVE and r[2].endswith('-'+str(year)[2:]):
            i=NO_NVE[int(r[1])]
        elif r[0]=='1996-'+str(year)[2:]:
            i=323
            r=['Langfjord','54']+r
        else:
            continue
        # Remove footnote markers attached to printed values.
        trip=tuple(F(re.sub(r'^\d+\)','',r[k])) for k in (5,7,9))
        out[i]=(trip,F(r[3]))
    assert set(out)==set(NO_NVE.values())
    return out

D=wgms()
A={}
for yr,path in ((2024,"nve24.txt"),(2025,"nve25.txt")):
    local=read_nve(path,yr)
    for i,(trip,weight) in local.items(): A[i,yr]=trip
for i,name in SWE.items():
    with open(name+".csv",encoding="utf-8") as f:
        rr={int(r['year']):r for r in csv.DictReader(f)}
    for yr in (2024,2025):
        r=rr[yr];w,s,p=map(F,[r["winter_balance"],r["summer_balance"],r["net_balance"]])
        c=F(r["cumulative_net"]); last=F(rr[yr-1]["cumulative_net"])
        if abs(w+s-p)>F(".002"):
            assert (i,yr)==(342,2025) and w+s==c-last==-p
            print("Riukojietna annual sign conflict:",float(p),"printed;",float(w+s),"from both checks")
            p=w+s
        if abs(c-last-p)>F(".002"):
            assert (i,yr)==(1461,2025) and -c-last==p
            print("Mårmaglaciären cumulative sign conflict:",float(c),"printed;",float(last+p),"from prior cumulative plus annual")
        A[i,yr]=(w,s,p)

def gap(G,yr,S=SOUTH,N=NORTH):
    return average(G[i,yr][2] for i in N)-average(G[i,yr][2] for i in S)

def panel(G,yr,group):
    return tuple(average(G[i,yr][j] for i in group) for j in range(3))

print("annual 2024 WGMS / source gaps:",float(gap(D,2024)),float(gap(A,2024)))
print("annual 2025 WGMS / source gaps:",float(gap(D,2025)),float(gap(A,2025)))
for group in (SOUTH,NORTH):
    for y in (2024,2025):
        print("group year source seasonal and annual",group[0],y,*map(float,panel(A,y,group)))
mean=lambda years:average(gap(D,y) for y in years)
Y=list(range(2015,2025))
print("2015–23, 2015–24 WGMS north−south",float(mean(Y[:-1])),float(mean(Y)))
assert [y for y in Y if mean([t for t in Y if t!=y])>0]==[2024]
margin=gap(A,2025)
stress=F(".30")+average([F(".30")]*2+[F(".05")]*4)
print("2025 illustrative error-box lower bound",float(margin-stress)); assert margin>stress
for y in (2024,2025):
    ones=[]; both=[]
    for g in IDS:
        ones.append(gap(A,y,tuple(i for i in SOUTH if i!=g),tuple(i for i in NORTH if i!=g)))
    for s,n in product(SOUTH,NORTH):
        both.append(gap(A,y,tuple(i for i in SOUTH if i!=s),tuple(i for i in NORTH if i!=n)))
    print("omission gap ranges",y,list(map(float,(min(ones),max(ones),min(both),max(both)))))
w0,s0,_=panel(A,2024,NORTH);w1,s1,_=panel(A,2025,NORTH)
print("North recovery components",float(w1-w0),float(s1-s0),float((s1-s0)/((w1-w0)+(s1-s0))))

# Fixed weighting sensitivity, not a regional inventory: use only the selected
# sites. Fix all weights for both years to their published 2024 areas.
area={i:a for i,(_,a) in read_nve("nve24.txt",2024).items()}
with zipfile.ZipFile("wgms.zip") as z:
    with io.TextIOWrapper(z.open("data/mass_balance.csv"),encoding="utf-8") as f:
        for r in csv.DictReader(f):
            i=int(r['glacier_id'])
            if i in SWE and int(r['year'])==2024: area[i]=F(r['area'])/10**6
assert set(area)==set(IDS)
def area_mean(yr,group):
    return sum(area[i]*A[i,yr][2] for i in group)/sum(area[i] for i in group)
for y in (2024,2025):
    print("fixed 2024 areas, north south gap",y,*map(float,(area_mean(y,NORTH),area_mean(y,SOUTH),area_mean(y,NORTH)-area_mean(y,SOUTH))))
assert gap(A,2024)==gap(D,2024)
