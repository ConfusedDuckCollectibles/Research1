"""Recompute a same-window brain-volume/clinical-result sign check from registry aggregates."""
from decimal import Decimal as D
from itertools import product
from math import sqrt
from pathlib import Path
import json,sys
from hashlib import sha256

TREAT={"OG000":"0.75 mg","OG001":"3 mg"}
V={"Bilateral Hippocampus":("hippocampus",1),
   "Bilateral Whole Lateral Ventricles":("ventricles",-1),
   "Bilateral Whole Brain":("whole brain",1)}
CL=[("CDR-SB",1),("ADAS-Cog13",1),("ADCS-iADL",-1),("MMSE",-1)]
def p_bound(s):
    """Conservative upper end, including rounding uncertainty for plain displayed values."""
    if s.startswith("<"):
        return D(s[1:])
    p=D(s)
    return min(D(1), p+D("0.5")*D(10)**p.as_tuple().exponent)

def pick(o,g,reg=None):
    hits=[p for p in o["analyses"] if p["groupIds"]==[g,"OG002"]
          and (reg is None or reg in {p.get("groupDescription"),p.get("nonInferiorityComment")})]
    assert len(hits)==1
    return hits[0]

def holm(ps):
    nxt=D(0);out=[None]*len(ps)
    for k,i in enumerate(sorted(range(len(ps)),key=lambda i:ps[i])):
        nxt=max(nxt,min(D(1),ps[i]*(len(ps)-k)))
        out[i]=nxt
    return out

def measurements(o):
    return o["classes"][0]["categories"][0]["measurements"]

def min_vs_hi_cd(o):
    low,hi,pla=measurements(o)
    assert [p["groupId"] for p in (low,hi,pla)]==["OG000","OG001","OG002"]
    # The reported arm LSMs have two decimal places; use their full rounding cells.
    gap=D(hi["value"])-D(low["value"])
    s=D(low["spread"])+D(hi["spread"])
    return gap,s+D(".01"),gap-D(".01")-D("1.96")*(s+D(".01"))

def main(path):
    raw=Path(path).read_bytes()
    r=json.loads(raw)
    oo=r["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"]
    assert r["protocolSection"]["identificationModule"]["nctId"]=="NCT05063539"
    print("Registry SHA256",sha256(raw).hexdigest())
    print("Registry update",r["protocolSection"]["statusModule"]["lastUpdatePostDateStruct"]["date"])
    rows=[]
    def direction(o,g,sign,v=None):
        h=pick(o,g,v)
        if D(h["paramValue"])*sign<=0:return D(1)
        return p_bound(h["pValue"])
    for pop,i in [("low-medium tau",0),("overall",1)]:
        m=oo[12+i]
        for (g,d),(region,(label,rs)),(j,(c,cs)) in product(TREAT.items(),V.items(),enumerate(CL)):
            k=oo[2+2*j+i]
            assert m["timeFrame"]==k["timeFrame"]=="Baseline, Week 76"
            v=direction(m,g,rs,region)
            w=direction(k,g,cs)
            # If either component null is true, the conjunction test is no smaller
            # than that component's p-value. No cross-endpoint covariance required.
            a,b=pick(m,g,region),pick(k,g)
            rows.append((pop,d,label,c,a["paramValue"],b["paramValue"],a["pValue"],b["pValue"],max(v,w)))
    assert len(rows)==48
    print("population | dose | MRI | clinical | MRI delta | clinical delta | MRI p | clinical p | Bonferroni upper p | Holm upper p")
    adjusted=holm([r[-1] for r in rows])
    passes=[]
    for row,ap in zip(rows,adjusted):
        *labs,p=row
        bon=min(D(1),len(rows)*p)
        print(*labs,bon,ap,sep=" | ")
        if bon<=D(".05"):passes.append(tuple(labs[:4]))
    assert len(passes)==4 and all(x[:2]==("overall","3 mg") for x in passes),passes
    assert {x[2:] for x in passes}==set(product(["whole brain","hippocampus"],["CDR-SB","ADCS-iADL"]))
    print("\nConservative high-vs-low dose CDR bounds under rounded arm SEs and any covariance")
    for ii in [2,3]:
        print(oo[ii]["title"],*min_vs_hi_cd(oo[ii]))
        assert min_vs_hi_cd(oo[ii])[2]>0
    print("\nTau PET minimum adjusted p-values")
    for indices in [[10],[11],[10,11]]:
        raw=[a["pValue"] for i in indices for a in oo[i]["analyses"]]
        assert all(not p.startswith("<") for p in raw)
        lo=[max(D(0),D(2)*D(p)-p_bound(p)) for p in raw]
        hi=[p_bound(p) for p in raw]
        print(indices,len(raw),min(holm(lo)),min(holm(hi)))
        assert min(holm(lo))>D(".05")
    print("\nMRI/clinical contributing population counts; lower overlap bounds refer only to analysis inclusion.")
    base=next(a for a in r["resultsSection"]["baselineCharacteristicsModule"]["measures"]
              if a["title"]=="Screening Tau Category")
    strata=[int(next(x["value"]for x in t["categories"][0]["measurements"] if x["groupId"]=="BG001")) for t in base["classes"]]
    assert strata==[86,23]
    for m,c,n in [(12,2,strata[0]),(13,3,sum(strata))]:
        def num(idx):
            return int(next(s["value"]for s in oo[idx]["denoms"][0]["counts"] if s["groupId"]=="OG001"))
        print(m,c,n,num(m),num(c),max(0,num(m)+num(c)-n))
if __name__=="__main__":
    main(sys.argv[1])
