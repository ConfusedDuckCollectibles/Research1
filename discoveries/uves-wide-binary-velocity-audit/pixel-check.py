"""Wavelength-independent check of topocentric pixel shifts with raw CCD44 data.
No use of the templates, correction, extraction function or detector from reduce.py.
"""
import csv
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter1d, median_filter
from scipy.signal import find_peaks
from scipy.interpolate import PchipInterpolator
from scipy.optimize import minimize_scalar
from astropy.io import fits
from itertools import combinations
y=np.arange(4096)
def extract(d,a):
    profile=lambda k: gaussian_filter1d(np.median(d[k-10:k+11],axis=0),4)
    yy=np.arange(328,3770,38)
    res={}
    for seq in [yy[yy>=2000],yy[yy<2000][::-1]]:
        b=a
        for k in seq:
            s=profile(k)
            near=s[b-12:b+13]
            q=b-12+np.argmax(near)
            if abs(q-b)>10:break
            res[k]=q; b=q
    if len(res)<50:return None
    x=np.array([res[k] for k in res]);ix=np.array(list(res))
    c=np.polynomial.polynomial.polyfit((ix-2000)/2000,x,4)
    tr=np.round(np.polynomial.polynomial.polyval((y-2000)/2000,c)).astype(int)
    if min(tr)<15 or max(tr)>d.shape[1]-16:return None
    f=np.sum(d[y[:,None],tr[:,None]+np.arange(-10,11)],axis=1)
    return np.clip(f/np.maximum(median_filter(f,125),1)-1,-.55,.15)
rows=[]
for grp in ['a','b']:
    spectra=[]
    for i,p in enumerate(sorted((Path('inputs')/grp).glob('*.fits'))):
        d=fits.getdata(p,2).astype(float)
        # Differential X alignment relative to first frame with full 2D broad profiles.
        pr=gaussian_filter1d(np.median(d[1960:2041],axis=0),4)
        if i==0:
            ref=pr
            peaks,_=find_peaks(ref,distance=56,prominence=(.12*np.ptp(ref),None))
            peaks=peaks[(peaks>146)&(peaks<2000)]
        xx=np.arange(220,1900)
        k=max(range(-85,86),key=lambda j:np.corrcoef(ref[xx],pr[xx+j])[0,1])
        spectra.append({int(a):extract(d,int(a+k)) for a in peaks})
    assert len(spectra)==4
    for i,j in combinations(range(4),2):
        lags=[]
        for a in peaks:
            si,sj=spectra[i][a],spectra[j][a]
            if si is None or sj is None:continue
            interp=PchipInterpolator(y,si)
            for lo,hi in [(430,1340),(1450,2490),(2670,3590)]:
                x=y[lo:hi]; z=sj[x]
                if np.std(z)<.01:continue
                def f(s): return -np.corrcoef(interp(x+s),z)[0,1]
                b=min(range(-13,14),key=f)
                opt=minimize_scalar(f,bounds=(b-1,b+1),method='bounded')
                if -opt.fun>.65 and abs(opt.x)<12:
                    lags.append(-opt.x)
        a=np.array(lags)
        med,low,high=np.percentile(a,[50,10,90]) if len(a)>0 else (np.nan,)*3
        rows.append([grp,i,j,len(a),med,low,high])
        print(grp,i,j,len(a),*[round(i,4) for i in (med,low,high)],flush=True)
with open('pixel-check.csv','w') as f:
    w=csv.writer(f);w.writerow(['group','frame0','frame1','n_windows','median_lag_pixels','p10','p90']);w.writerows(rows)
