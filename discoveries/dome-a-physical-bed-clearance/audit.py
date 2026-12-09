"""Audit public Dome A output without extracting or modifying the source zip.

Run: python3 audit.py records.zip (requires NumPy).
"""
from bisect import bisect_left
from io import BytesIO
from math import asin, cos, radians, sin, sqrt
import sys
from zipfile import ZipFile
import numpy as np

def load(z, name, filename):
    return np.loadtxt(BytesIO(z.read(f"{name}/{filename}.txt")))

def interp_scalar(x, xs, ys):
    i = bisect_left(xs, x)
    assert 0 < i < len(xs)
    return ys[i-1] + (ys[i]-ys[i-1]) * (x-xs[i-1]) / (xs[i]-xs[i-1])

def distance(lat, lon, lat0, lon0):
    a,b,d = map(radians,(lat,lat0,lon-lon0))
    return 2*6371*asin(sqrt(sin((a-b)/2)**2+cos(a)*cos(b)*sin(d/2)**2))

def check(z,name):
    out=load(z,name,"agebottom")
    mis=load(z,name,"resi_sd")
    melt=load(z,name,"m")
    ag=load(z,name,"agematrix")
    dep=load(z,name,"y_depth")
    assert np.array_equal(out[:,:3],mis[:,:3]) and np.array_equal(out[:,:3],melt[:,:3])
    assert ag.shape==dep.shape and len(out)==ag.shape[1]
    # The first two file labels are swapped. The first values are about -80 deg
    # at these south-polar sites, and the second about +77 deg longitude.
    assert np.all((-82<out[:,0])&(out[:,0]<-78)&(75<out[:,1])&(out[:,1]<79))
    b=out[:,4]>=1e6
    assert np.array_equal(b,np.isfinite(out[:,11]))
    ids=np.flatnonzero(b)
    assert np.all(out[ids,3]>out[ids,21])
    reconstructed = np.array([np.interp(1000,ag[:-1,i],dep[:-1,i]) for i in ids])
    scalar = [interp_scalar(1000,ag[:-1,i].tolist(),dep[:-1,i].tolist()) for i in ids]
    assert np.max(np.abs(reconstructed-scalar)) < 1e-9
    assert np.max(np.abs(reconstructed-(out[ids,3]-out[ids,16]))) < 1e-7
    physical=out[ids,21]-reconstructed
    old200=physical>=200
    assert np.array_equal(old200,out[ids,9]>=1e6)
    good=mis[ids,3]<=2
    basic=(melt[ids,3]>=0)&(melt[ids,3]<1e-3)&(out[ids,11]<=20000)
    print(name, 'total / reaching 1 Ma / mechanical >=200 / physical >=200 / both physical & misfit<=2:',
          len(out),len(ids),int(np.sum(out[ids,16]>=200)),int(sum(old200)),int(sum(old200&good)))
    print('  Max physical height at 1 Ma; best misfit at physical >=200:',
          f'{max(physical):.4f} m; {min(mis[ids[old200],3]):.6f}')
    for area,lon,lat,radius in [('A',76.89,-80.47,2.5),('B',77.12,-80.42,3),('C',77.14,-80.37,8)]:
        inside=np.array([distance(out[i,0],out[i,1],lat,lon)<=radius for i in ids])
        select=inside&basic
        print(f'  Area {area}: old, low melt and usable density {sum(select)}; physical >=200: {sum(select&old200)}; both physical & misfit <=2: {sum(select&old200&good)}')
    if name=="C21KL":
        j=int(np.argmin(abs(out[:,4]-1737000)))
        a=ag[:-1,j].tolist()
        d=dep[:-1,j].tolist()
        bed=out[j,21]
        print(f'  Kunlun match at {out[j,2]:.1f} km: bottom {interp_scalar(bed,d,a):.3f} ka, age 200 m above bed {interp_scalar(bed-200,d,a):.3f} ka,'
              f'  heights mechanical {out[j,16]:.3f} m, physical {bed-interp_scalar(1000,a,d):.3f} m, archived misfit {mis[j,3]:.6f}')
    return len(ids),int(np.sum(out[ids,16]>=200)),int(sum(old200)),int(sum(old200&good))

with ZipFile(sys.argv[1]) as z:
    total=np.sum([check(z,name) for name in ('C21KL','C21DomeA')],axis=0)
    assert list(total)==[294,254,13,0]
    print('Overall:', *total)
