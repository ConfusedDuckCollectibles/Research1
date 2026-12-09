"""Audit metric identities in the publisher's machine-readable tables."""
from fractions import Fraction as F
from math import sqrt
import argparse
from urllib.request import urlopen
from xml.etree import ElementTree as ET

URL = "https://tc.copernicus.org/articles/20/7341/2026/tc-20-7341-2026.xml"
OASIS = "{http://docs.oasis-open.org/ns/oasis-exchange/table}"
EPS = F(1,200)  # half of 0.01, conservatively inclusive

def rows(xml, key):
    table = xml.find(f".//table-wrap[@id='{key}']")
    return [[" ".join("".join(e.itertext()).split()) for e in row]
            for row in table.iter(OASIS+"row")]

def val(x, integer=False):
    return int(x.replace(" ","")) if integer else F(x)

def interval(v):
    return v-EPS,v+EPS

def overlap(x,y):
    return max(x[0],y[0])<=min(x[1],y[1])

def pool(a,b,n,k,quad=False):
    if quad:
        a=tuple(x*x for x in a)
        b=tuple(x*x for x in b)
    return tuple((x*n+y*k)/(n+k) for x,y in zip(a,b))

def transform(x,quad):
    return tuple(t*t for t in x) if quad else x

def format_(x,quad=False):
    return f"{sqrt(x) if quad else float(x):.4f}"

def analyze(xml):
    for table in ('T3','T5'):
        rr=rows(xml,table)
        # The first table includes a superheader for retrieval/benchmark.
        models=next(r[2:] for r in rr if 'LGBM' in r)
        blocks={}
        for r in rr:
            if len(r)<3: continue
            group,metric,*vs=r
            if group.lower() in ("rmse","bias","mae"):
                metric,vs=group,r[1:]
            if metric=='N':
                current=group;blocks[group]={'N':[val(v,True) for v in vs]}
            elif metric.lower() in ('rmse','bias','mae'):
                blocks[current][metric.upper()]=[val(v) for v in vs]
        assert all(len(d[m])==len(models) for d in blocks.values() for m in ("N","RMSE","BIAS","MAE"))
        print(table, 'rows failing MAE <= RMSE even after rounding:')
        fail=[]
        for group in ('ALL','FYI','MYI'):
            d=blocks[group]
            for name,mae,rmse in zip(models,d['MAE'],d['RMSE']):
                if mae-EPS>rmse+EPS:
                    fail.append((group,name))
                    print(f" {group} {name}: MAE {float(mae):.2f} > RMSE {float(rmse):.2f}; minimum gap {float(mae-rmse-2*EPS):.2f} cm")
        if table=='T3': assert fail==[(g,'MW99') for g in ('ALL','FYI','MYI')]
        else: assert not fail
        no_weight=[]
        print(table,'pooled rows incompatible with subgroup metrics (same matchups assumed):')
        big,fyi,myi=(blocks[g] for g in ('ALL','FYI','MYI'))
        for k,name in enumerate(models):
            n,j=fyi['N'][k],myi['N'][k]
            assert n+j==big['N'][k]
            for metric in ('RMSE','BIAS','MAE'):
                quad=metric=='RMSE'
                p=pool(interval(fyi[metric][k]),interval(myi[metric][k]),n,j,quad)
                o=transform(interval(big[metric][k]),quad)
                h1,h2=(transform(interval(d[metric][k]),quad) for d in (fyi,myi))
                if not overlap((min(h1[0],h2[0]),max(h1[1],h2[1])),o):
                    no_weight.append((name,metric))
                if not overlap(p,o):
                    print(f" {name:4} {metric}: pooled interval {format_(p[0],quad)}–{format_(p[1],quad)} vs printed {float(big[metric][k]):.2f}")
        print(table, 'incompatible even with arbitrary nonnegative subgroup weights:',no_weight)
        assert no_weight==([('LSTM','MAE')] if table=='T5' else [])
    print("T6: centered RMSE, with rounding intervals, in m")
    r=rows(xml,'T6'); d={row[0].lower():row[1:] for row in r}
    centers={}
    for name,v,b in zip(r[0][1:],d['rmse'],d['bias']):
        v,b=F(v),F(b)
        lo,hi=(v-EPS)**2-(b+EPS)**2,(v+EPS)**2-(b-EPS)**2
        centers[name]=(lo,hi)
        print(f" {name:4} {sqrt(v*v-b*b):.4f} [{sqrt(lo):.4f}, {sqrt(hi):.4f}]")
    assert centers['FT4'][1]<min(v[0] for name,v in centers.items() if name!='FT4')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('xml',nargs='?')
    args=p.parse_args()
    if args.xml:
        x=ET.parse(args.xml)
    else:
        with urlopen(URL,timeout=25) as r:
            x=ET.parse(r)
    analyze(x)
