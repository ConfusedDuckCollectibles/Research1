#!/usr/bin/env python3
"""Compare the published ranking against its own supplement and archived observations."""
import hashlib
import json
import re
import sys
from zipfile import ZipFile
from xml.etree import ElementTree as ET

import numpy as np

ARCHIVE_SHA = 'd9aedc090810ba31131e5a8272dcd10eb9a2dc5420da5ff3a2fb39078c528024'
SUPPLEMENT_SHA = '0cb3df2b78258f299f832885461052fedab0a2600920eca50441f7cd9664c3d6'
IDS = ('1982/83','1987/88','1991/92','1994/95','1997/98','2002/03',
       '2004/05','2006/07','2009/10','2015/16','2018/19','2023/24')
STRONG = ('1987/88','1997/98','2009/10','2015/16','2023/24')
NS = {'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}


def zip_verified(path, sha):
    with open(path, 'rb') as f:
        assert hashlib.file_digest(f, 'sha256').hexdigest() == sha
    return ZipFile(path)


def word_text(elem):
    return ''.join(i.text or '' for i in elem.findall('.//w:t', NS)).strip()


def tables(doc):
    root = ET.fromstring(doc.read('word/document.xml'))
    ts = {}
    for tb in root.findall('w:body/w:tbl',NS):
        rows = [[word_text(c) for c in r.findall('w:tc',NS)]
                for r in tb.findall('w:tr',NS)]
        if len(rows) == 13 and [r[0] for r in rows[1:]] == list(IDS):
            ts[rows[0][1]] = {r[0]:r[1:] for r in rows[1:]}
    peaks = ts['Peak month']
    full = next(v for k,v in ts.items() if k.startswith('Peak anomaly'))
    lag = {e: None if values[-1]=='NA' else int(values[-1]) for e, values in peaks.items()}
    for e, values in full.items():
        assert (None if values[1]=='NA' else int(values[1])) == lag[e]
    return peaks, full, lag


with zip_verified(sys.argv[1], ARCHIVE_SHA) as arc, zip_verified(sys.argv[2],SUPPLEMENT_SHA) as doc:
    prefix='Zenodo_submission_aligned_v2/processed_data/figure1/'
    raw=arc.read(prefix+'global.txt').decode()
    oni=arc.read(prefix+'oni.ascii.txt').decode()
    peaks,full,published=tables(doc)
rows=[l.split() for l in raw.splitlines() if re.match(r'^\s*\d{4}\s',l)]
season='DJF JFM FMA MAM AMJ MJJ JJA JAS ASO SON OND NDJ'.split()
oni_data={(int(y),season.index(s)+1):float(a) for s,y,_,a in
          (l.split() for l in oni.splitlines()[1:] if l.strip())}
C=np.array([float(r[5]) for r in rows])
assert [(int(r[0]),int(r[1])) for r in rows]==[(1979+i//12,1+i%12) for i in range(len(C))]
dates=[tuple(map(int,peaks[e][0].split('-'))) for e in IDS]
an=np.array([(y-1979)*12+m-1 for y,m in dates])
# Preserve common support for every tested growth window.
t=np.arange(12,len(C)-6)
keep=~np.any((t[:,None]-an>=-6)&(t[:,None]-an<=21),axis=1)
x=t[keep]; dist=abs(x[None,:]-t[:,None]); off=x[None,:]-t[:,None]
h=np.partition(dist,119,axis=1)[:,119]
W=(1-np.minimum(dist/h[:,None],1)**3)**3


def anomaly(g, method):
    yfit=g[keep]
    robust=np.ones(len(yfit))
    for k in range(3):
        w=W*robust
        if method=='normal_equations':
            s=w.sum(1); sx=(w*off).sum(1)
            sxx=(w*off**2).sum(1); sy=(w*yfit).sum(1); sxy=(w*off*yfit).sum(1)
            trend=(sxx*sy-sx*sxy)/(s*sxx-sx*sx)
        else:
            trend=[]
            for row,dx in zip(w,off):
                sw=np.sqrt(row)
                mat=np.column_stack((sw,sw*dx))
                trend.append(np.linalg.lstsq(mat,sw*yfit,rcond=None)[0][0])
            trend=np.array(trend)
        e=abs(yfit-trend[keep])
        med=np.median(e)
        if med==0:break
        robust=(1-np.minimum(e/(6*med),1)**2)**2
    r=g-trend
    return r-np.array([np.mean(r[t%12==i%12]) for i in t])


res={}
for w in (4,6,8,10,12):
    g=(C[t+w//2]-C[t-w//2])*12/w
    a=anomaly(g,'normal_equations')
    assert np.max(abs(a-anomaly(g,'weighted_lstsq')))<1e-10
    out={}
    for e, idx in zip(IDS,an):
        y=a[np.searchsorted(t,idx):np.searchsorted(t,idx)+18]
        assert len(y)==18
        lag=int(np.argmax(y)) if np.max(y)>0 else None
        out[e]={'lag_months':lag,'cumulative_anomaly_ppm':round(float(y.sum()/12),5)}
    res[w]=out
assert {k:v['lag_months'] for k,v in res[12].items()}==published
target=published['2023/24']
later={e:k for e,k in published.items() if k is not None and k>target}
assert later=={'1994/95':13,'2004/05':11,'2006/07':14}
assert max(published[e] for e in STRONG)==target
assert res[6]['2023/24']['lag_months']==3 and res[6]['1987/88']['lag_months']==10
print(json.dumps({'at_12_months_others_later':later,'supplement_lags':published,
              'oni_strength_of_later_events':{e:oni_data[dates[IDS.index(e)]] for e in later},
              'observed_growth_window_checks':res},indent=2))
