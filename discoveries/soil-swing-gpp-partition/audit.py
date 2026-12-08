from decimal import Decimal, ROUND_HALF_EVEN
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from zipfile import ZipFile
from xml.etree.ElementTree import iterparse
import argparse

NS="{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
def xml_rows(file,sheet):
    with ZipFile(file) as z, z.open(f"xl/worksheets/sheet{sheet}.xml") as f:
        for event,e in iterparse(f,events=["end"]):
            if e.tag!=NS+"row":
                continue
            if e.get("r")!="1":
                r={}
                for c in e:
                    ref=c.get("r","")
                    if ref[0:1] not in ("A","B","C"):
                        continue
                    v=c.find(NS+"v")
                    if v is not None:
                        r[ref[0]]=Decimal(v.text)
                if len(r)==3:
                    yield r["A"],r["B"],r["C"]
            e.clear()
def excel_rows(file,sheet):
    import openpyxl
    w=openpyxl.load_workbook(file,read_only=True,data_only=True)
    s=w.worksheets[sheet-1]
    for x,y,g in s.iter_rows(min_row=2,max_col=3,values_only=True):
        if x is not None and y is not None and g is not None:
            yield Decimal(str(x)),Decimal(str(y)),Decimal(str(g))
    w.close()
def rounded_units(rows,digits):
    result={}
    for x,y,z in rows:
        lon,lat=int(x*1000),int(y*1000)
        assert lon%250==lat%250==125
        v=z*10**digits
        milli=v.to_integral_value(rounding=ROUND_HALF_EVEN)
        assert abs(v-milli)<Decimal("1e-8")
        assert (lon,lat) not in result
        result[(lon,lat)]=int(milli)
    return result

def run(data,reader,stage):
    totals={}
    for f,ids,digits,scale in [("fig3_source_data.xlsx",[1,2,3,4,5,6,7,8] if stage else [4,8],2,10000),("fig4_source_data.xlsx",[1,2],2,100000)]:
        for s in ids:
            a=rounded_units(reader(data/f,s),digits)
            groups=Counter()
            for (lon,lat),v in a.items():
                groups["cells"]+=1
                groups["net"]+=v
                groups["gains"]+=max(v,0)
                groups["losses"]+=min(v,0)
                if abs(lat)<23500:
                    groups["tropical"]+=v
                else:
                    groups["extratropical"]+=v
            totals[(f,s)]=(groups,scale)
            print(f,s,groups["cells"]," ".join(f"{groups[k]/scale:.5f}" for k in ("net","tropical","extratropical","gains","losses")),flush=True)
    def w(group,kind,sheets):
        return sum(F(totals[(f"fig{kind}_source_data.xlsx",s)][0][group],totals[(f"fig{kind}_source_data.xlsx",s)][1]) for s in sheets)
    for k in ("net","tropical","extratropical"):
        den=w(k,3,[4,8]);num=w(k,4,[1,2])
        print(k, float(den),float(num),f"{100*float(num/den):.6f}%")
    print("gross-offset fraction",f"{100*float(-w('gains',4,[1,2])/w('losses',4,[1,2])):.6f}%")
    if stage:
        for ss in ((1,2,3,4),(5,6,7,8)):
            assert w("net",3,ss[:3])==w("net",3,[ss[3]])
        for name,ss in [("Drought",(1,7)),("Swing",(2,6)),("Wet",(3,5))]:
            v=w("net",3,ss)
            print(name,float(v),f"{100*float(v/w('net',3,[4,8])):.6f}%")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("directory",type=Path)
    p.add_argument("--excel-reader",action="store_true")
    p.add_argument("--stages",action="store_true")
    a=p.parse_args()
    run(a.directory,excel_rows if a.excel_reader else xml_rows,a.stages)
