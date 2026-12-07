#!/usr/bin/env python3
"""Independent downcast geometry check, no velocity inference."""
from pathlib import Path
import re
import numpy as np
import gsw

def read(station):
    text=(Path('casts')/f'hly2101_{station:03}.cnv').read_text(encoding='latin1')
    head, data = re.split(r'^\*END\*\s*$',text,maxsplit=1,flags=re.M)
    a=np.loadtxt(data.splitlines())
    rows=a[:np.argmax(a[:,0])+1]
    assert np.all(np.diff(rows[:,0])>0)
    for k,v in [(0,'prDM'),(1,'depSM'),(2,'t090C'),(13,'sal00')]:
        assert re.search(rf'^# name {k} = {v}:',head,re.M)
    rows=rows[(rows[:,13]>19)&(rows[:,13]<36)&(rows[:,1]>0)&(rows[:,2]>-3)&(rows[:,2]<12)]
    z=rows[:,1]; p=rows[:,0]; t=rows[:,2]; sp=rows[:,13]
    def geo(key):
        deg,minute,sign=re.search(rf'NMEA {key} = (\d+) ([\d.]+) ([NSEW])',head).groups()
        return (int(deg)+float(minute)/60)*(-1 if sign in 'SW' else 1)
    lat=geo('Latitude');lon=geo('Longitude')
    z=-gsw.z_from_p(p,lat)
    sa=gsw.SA_from_SP(sp,p,lon,lat)
    ct=gsw.CT_from_t(sa,t,p)
    sg=gsw.sigma0(sa,ct)
    return lon,lat,z,p,t,sp,sg,ct

def lengths(z,s,limit):
    dz=np.diff(z)
    a=s[:-1];b=s[1:]
    net=np.where((a>=limit)&(b>=limit),1.,0.)
    flips=(a>=limit)!=(b>=limit)
    net[flips]=np.maximum(a[flips]-limit,b[flips]-limit)/abs(a[flips]-b[flips])
    return float(net@dz)

def summarize(name,ids):
    prof=sorted([(i,read(i)) for i in ids],key=lambda kv:kv[1][1])
    xs=np.r_[0,np.cumsum(gsw.distance([v[0] for i,v in prof],[v[1] for i,v in prof]))]
    bottom=np.array([v[2][-1] for i,v in prof])
    lat=np.array([v[1] for i,v in prof])
    clip_lo,clip_hi=70+50.23/60,71+18.64/60
    cl=np.r_[clip_lo,lat[(lat>clip_lo)&(lat<clip_hi)],clip_hi]
    def integrate(y,m):
        if m:
            return np.trapezoid(np.interp(cl,lat,y),np.interp(cl,lat,xs))
        return np.trapezoid(y,xs)
    print(name, len(prof), 'width km',xs[-1]/1e3,'section observed area km2',np.trapezoid(bottom,xs)/1e6)
    for i,v in prof:
        lon,latitude,z,p,t,sp,s,ct=v
        region=(s>=27.25)
        print(i,round(latitude,4),round(z[-1],1),round(z[region][0],1) if region.any() else '-',round(lengths(z,s,27.25),1),round(ct[-1],3),round(sp[-1],3))
    for limit in [27.15,27.20,27.25,27.30,27.35]:
        thick=np.array([lengths(v[2],v[6],limit) for i,v in prof])
        area=np.trapezoid(thick,xs)
        deep=bottom>=400
        print(limit, 'area km2',area/1e6,'fraction',area/np.trapezoid(bottom,xs),'deep mean and n',np.mean(thick[deep]),sum(deep),
              'common latitude area/dense fraction',integrate(thick,True)/1e6,integrate(thick,True)/integrate(bottom,True))
        if limit==27.25:
            # Independent midpoint-like integration using pressure-to-depth sample cells
            # bounded by neighboring sample midpoints, rather than crossing interpolation.
            alt=[]
            for i,v in prof:
                z=v[2]
                dx=np.diff(np.r_[z[0],(z[:-1]+z[1:])/2,z[-1]])
                alt.append(dx[v[6]>=limit].sum())
            print('sample-cell area km2',integrate(alt,False)/1e6)
            print('deep station first crossing median', np.median([v[2][v[6]>=limit][0] for (i,v),k in zip(prof,deep) if k]))
            print('mean thickness at fixed overlapping 200-400m', np.mean([lengths(np.r_[200.,v[2][(v[2]>200)&(v[2]<400)],400.],
                              np.interp(np.r_[200.,v[2][(v[2]>200)&(v[2]<400)],400.],v[2],v[6]),limit)
                              for (i,v),k in zip(prof,deep) if k]))

if __name__=='__main__':
    summarize('outer',range(91,106))
    summarize('inner',range(106,118))

