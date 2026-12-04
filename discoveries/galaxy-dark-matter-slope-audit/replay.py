"""Evaluate the published slope curves and stress the measured galaxies' slope and mass."""
from bisect import bisect_right
from math import log10
from statistics import median
import json
import sys

import fitz
import numpy as np

from files import inputs
from pdf_paths import paths

MODELS = {
    # Names and left panel paths confirmed against the figure legend.
    # Each pair indexes the same vector path in the PDF stream and in MuPDF.
    'TNG100': (3, 3), 'SIMBA100': (4, 4), 'EAGLE': (5, 5),
    'AIDA CDM': (8, 8), 'AIDA SIDM1': (9, 9), 'AIDA vSIDM': (10, 10),
}

def parse(text):
    rows=[]
    for line in text.splitlines():
        if not line.strip() or line.startswith('#') or line.startswith('name'): continue
        row=line.split()
        def unpack(i):
            a,b=row[i].rstrip(']').split('[')
            lo,hi=b.split(',')
            return list(map(float,(a,lo,hi)))
        x,xl,xu=unpack(2)
        g,gl,gu=unpack(16)
        m5,*_=unpack(12); m20,*_=unpack(14)
        assert abs(g-(3-(m20-m5)/log10(4)))<.005001+.010001/log10(4)
        assert xl<=x<=xu and gl<=g<=gu
        rows.append((row[0],x,xl,xu,g,gl,gu))
    assert len(rows)==len(set(r[0] for r in rows))==136
    return rows

def pdf_vertices(drawing):
    a=drawing['items']
    assert all(item[0]=='l' for item in a)
    return np.array([tuple(a[0][1])]+[tuple(item[-1]) for item in a])

def transform(pts):
    # Figure extents in PDF points, verified independently from axis ticks.
    return [(9+3*(x-42.0236168)/(256.8109436-42.0236168),
             2.7*(258.1044312-y)/(258.1044312-43.3170929)) for x,y in pts]

def polygon_band_lower(vertices):
    # Larger PDF y is the lower *physical* slope. Merge duplicate paths' vertices.
    per_x={}
    for x,y in vertices:
        x=round(float(x),4)
        per_x[x]=max(per_x.get(x,-float('inf')),float(y))
    return sorted(per_x.items())

def interpolate(x,pts):
    if x<pts[0][0] or x>pts[-1][0]:
        raise ValueError("No extrapolation is permitted")
    k=min(len(pts)-2,bisect_right([p[0] for p in pts],x)-1)
    a,b=pts[k];c,d=pts[k+1]
    return b+(d-b)*(x-a)/(c-a)

def decision(rows,pts):
    center=set()
    interval=set()
    nominal=set()
    margins={}
    for name,x,xl,xu,g,gl,gu in rows:
        if pts[0][0]+.00002<=x<=pts[-1][0]-.00002:
            center.add(name)
            if g<interpolate(x,pts): nominal.add(name)
        lo,hi=xl-.0051,xu+.0051
        if pts[0][0]<=lo and hi<=pts[-1][0]:
            interval.add(name)
            sim_min=min(interpolate(lo,pts),interpolate(hi,pts),*[y for x,y in pts if lo<x<hi])
            margins[name]=sim_min-(gu+.0051)
    return center,interval,nominal,{k for k,v in margins.items() if v>0},margins

def calc(rows,bands):
    def four(d):
        return dict(zip(('central_mass_in_range','full_mass_interval_in_range',
                         'central_below','still_below_after_interval_stress'),
                        [len(x) for x in d[:4]]))
    rows_high=[r for r in rows if r[1]>10.5]
    groups={'all_136':rows,'rounded_stellar_mass_strictly_above_10_5':rows_high}
    out={}
    for group,rr in groups.items():
        comp={name:decision(rr,p) for name,p in bands.items()}
        cc=[name+' p16' for name in list(MODELS)[:4]]
        aa=[name+' p16' for name in MODELS]
        merged=lambda names:tuple(set.intersection(*[comp[n][j] for n in names]) for j in range(4))
        out[group]={name:four(d) for name,d in comp.items()}
        out[group]['all four CDM lower edges']=four(merged(cc))
        out[group]['all six lower edges']=four(merged(aa))
    gaps=list(decision(rows,bands['TNG100 p16'])[4].values())
    assert len(gaps)==136
    out['extra_uniform_slope_shift'] = {
        'still_below_counts': {str(j):int(sum(g>j for g in gaps)) for j in [0,.05,.07,.1,.2,.3,.4]},
        'first_shift_leaving_at_most_21_below': float(sorted(gaps, reverse=True)[21]),
        'median_minimum_inner_outer_mass_ratio_multiplier_among_still_below': float(4**median(g for g in gaps if g>0)),
    }
    return out

def main():
    if len(sys.argv) not in (1,3):
        raise SystemExit('Use no arguments, or pass DATA.txt and FIGURE.pdf.')
    table,fig=inputs(*sys.argv[1:])
    rows=parse(table)
    direct=paths(fig)
    one={}
    two={}
    with fitz.open(stream=fig,filetype='pdf') as doc:
        other=doc[0].get_drawings()
        for name,(i,j) in MODELS.items():
            assert direct[i][0]==b'f' and other[j]['type']=='f'
            one[name+' p16']=transform(polygon_band_lower(direct[i][4]))
            two[name+' p16']=transform(polygon_band_lower(pdf_vertices(other[j])))
        one['TNG100 median']=transform(direct[401][4])
        two['TNG100 median']=transform(pdf_vertices(other[537]))
        one['TNG100-dark median']=transform(direct[402][4])
        two['TNG100-dark median']=transform(pdf_vertices(other[538]))
    A=calc(rows,one)
    B=calc(rows,two)
    for name in one:
        d=decision(rows,one[name]);e=decision(rows,two[name])
        assert d[:4]==e[:4], name
        assert max(abs(d[4][k]-e[4][k]) for k in d[4])<8e-6
    assert A['all_136']==B['all_136']
    assert A['rounded_stellar_mass_strictly_above_10_5']==B['rounded_stellar_mass_strictly_above_10_5']
    print(json.dumps(A,indent=2))

if __name__=='__main__':
    main()
