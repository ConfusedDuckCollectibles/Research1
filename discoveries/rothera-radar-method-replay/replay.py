"""Replay the public Rothera derived numbers and audit the peak selector."""
import cmath
import json
import pathlib
import re
import urllib.request
import numpy as np
import pandas as pd
from scipy.signal import argrelextrema

COMMIT="f6e2c31db79cccfa537763580a419c0978eb02fb"
BASE=f"https://raw.githubusercontent.com/robbiemallett/rothera_flooding/{COMMIT}/code/"
def source(name):
    p=pathlib.Path(name)
    if not p.exists():
        p.write_bytes(urllib.request.urlopen(BASE+name,timeout=30).read())
    return p
def outputs(name, needle):
    data=json.loads(source(name).read_text())
    c=next(x for x in data['cells'] if needle in ''.join(x.get('source',[])))
    return '\n'.join(''.join(x.get('text',x.get('data',{}).get('text/plain',[]))) for x in c.get('outputs',[]))

def wave(day):
    f=source(f'index_chasing_{day}_tmp_ku.csv')
    d=pd.read_csv(f)
    step, intercept=np.polyfit(d.shifts,d.range_shift,1)
    assert np.max(abs(step*d.shifts+intercept-d.range_shift))<1e-12
    assert abs(step-.00762939453125)<1e-12
    rows=[]
    for r in d.itertuples():
        v=np.fromstring(r.vv.strip('[]'),sep=' ')
        h=np.fromstring(r.hv.strip('[]'),sep=' ')
        z=(np.arange(len(v))-r.shifts)*step
        x=np.arange(-.1,.5,.001)
        def channels(x):
            return np.interp(x,z,v),np.interp(x,z,h)
        def cand(v):
            p=argrelextrema(v,np.greater)[0]
            return p[v[p]>10**(-44/10)][1:]
        vi,hi=channels(x)
        c=cand(vi)
        a=c[np.argmax(vi[c])]
        b=c[np.argmax(hi[c])]
        row=[x[a],x[b],vi[a],vi[b]]
        # Alternative: find the actual cross-channel local maximum first,
        # and only then select the nearest eligible co-channel peak.
        xx=np.arange(-.1,3-r.range_shift,.001)
        vi,hi=channels(xx)
        cc=cand(vi)
        for guard in (0.,.025,.05,.075,.10):
            p=argrelextrema(hi,np.greater)[0]
            p=p[xx[p]>guard+1e-9]
            cross=p[np.argmax(hi[p])]
            c=cc[np.argmin(abs(xx[cc]-xx[cross]))]
            row.extend([xx[c],vi[c]])
        rows.append(row)
    a=np.array(rows)
    cols=['r_amax','r_xmax','p_amax','p_xmax']
    err=abs(a[:,:4]-d[cols].to_numpy()).max(axis=0)
    print(day,len(d),'agreement',int((d.r_amax==d.r_xmax).sum()),'replay max abs differences',err)
    print('notebook replay range mismatches CoPol, CrossPol:',(abs(a[:,:2]-d[cols[:2]].to_numpy())>1e-8).sum(axis=0))
    if day=='02': assert err[0]<1e-8 and err[2]<1e-8
    if day=='03': assert err[1]<1e-8 and err[3]<1e-8
    print('guard: number of different peaks from notebook reconstruction, from CSV, mean relative to reported CSV')
    for i,g in enumerate((0.,.025,.05,.075,.10)):
        j=4+2*i
        print(g,int(sum(abs(a[:,j]-a[:,1])>1e-8)),int(sum(abs(a[:,j]-d.r_xmax)>1e-8)), a[:,j+1].mean()/d.p_xmax.mean())
    return d

def fresnel(a,b):
    return abs((a-b)/(a+b))**2
def reflectivity():
    # Obtain complex model values from the archived notebook output,
    # then calculate Fresnel factors independently by standard-library cmath.
    text=outputs("3_GEOPHYS_AND_WEATHER.ipynb","df['loss_tangent_50']")
    e={int(a):complex(float(b),float(c)) for a,b,c in re.findall(r'^\s*(\d+)\s+(\d+\.\d+)\+\s*(\d+\.\d+)j',text,re.M)}
    assert len(e)==33
    pairs=[(3,4),(7,8),(12,13),(17,18),(24,25),(30,31)]
    wrong=np.mean([fresnel(e[i],e[j]) for i,j in pairs])
    corrected=np.mean([fresnel(cmath.sqrt(e[i]),cmath.sqrt(e[j])) for i,j in pairs])
    # Select deepest dry row and wet row exported by the author for each pit.
    deepest=[(3,4),(7,9),(12,14),(17,19),(23,25),(29,32)]
    r=[fresnel(cmath.sqrt(e[i]),cmath.sqrt(e[j])) for i,j in deepest]
    assert abs(wrong-.4090838453)<1e-6
    print('Post: released cell direct epsilon, corrected same pairs, corrected deepest samples:',wrong,corrected,np.mean(r))
    print('post deepest per pit:',r)
    from smrt.permittivity.saline_ice import saline_ice_permittivity_pvs_mixing as ice
    from smrt.permittivity.saline_snow import saline_snow_permittivity_geldsetzer09 as snow
    T=[-4.8,-4.9,-4.8,-4.9,-4.7,-4.6,-4.7]
    Si=[16.39,18.53,22.05,17.45,19.06,23.98,22.23]
    Ss=[17.98,19.47,21.11,20.68,22.64,20.69,22.18]
    dens=[176,176,184,188,184,184,192]
    for freq in (13e9,13.5e9):
        v=[]
        for t,si,ss,rho in zip(T,Si,Ss,dens):
            ei=ice(freq,273.15+t,si/1000*(-49.185/t+.532))
            es=snow(freq,rho,273.15+t,ss/1000)
            v.append(fresnel(cmath.sqrt(ei),cmath.sqrt(es)))
        print('Corrected pre at GHz, mean, SD, post/pre:',freq/1e9,np.mean(v),np.std(v),np.mean(r)/np.mean(v))

if __name__=='__main__':
    start_means=outputs("HC_20260923.ipynb","print(np.nanmean(p_xmaxs))")
    start_meds=outputs("HC_20260923.ipynb","print(np.nanmedian(p_xmaxs))")
    b,bm=([float(v) for v in x.splitlines()[:3]] for x in (start_means,start_meds))
    for day in ('02','03'):
        d=wave(day)
        for i,c in ((0,'p_xmax'),(2,'p_amax')):
            print(day,c,'reported mean ratio',d[c].mean()/b[i],'median ratio',d[c].median()/bm[i])
    reflectivity()
