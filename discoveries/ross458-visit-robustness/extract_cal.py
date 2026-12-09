"""Recenter on the median NRS1 spatial trace in each visit."""
from pathlib import Path
import warnings
import numpy as np
from astropy.io import fits
warnings.filterwarnings('ignore',message='All-NaN slice encountered')
band={'white':(1.10,1.63),'j':(1.21,1.32),'h':(1.54,1.60),'water':(1.35,1.43),
      'm38':(3.8,4.2),'m42':(4.2,4.6),'m46':(4.6,5.0)}
all_rows={h:[] for h in (2,3)}
for v in ('001','002'):
    qq=sorted(Path('.').glob(f'jw05226{v}001*seg*_nrs1_calints.fits'))
    assert len(qq)==3
    sci=[]; dq=[]; times=[]; ll=[]
    for fn in qq:
        with fits.open(fn) as d:
            sci.append(d['SCI'].data.copy());dq.append(d['DQ'].data.copy())
            ll.append(np.array(d['WAVELENGTH'].data,copy=True))
            times.append(np.asarray(d['INT_TIMES'].data['int_mid_BJD_TDB'],dtype=float))
    S=np.concatenate(sci);D=np.concatenate(dq);T=np.concatenate(times)
    integr_ok=np.isfinite(S)&((D&1)==0)
    med=np.nanmedian(np.where(integr_ok,S,np.nan),axis=0)
    row=11 if v=='001' else 15
    assert row==np.nanargmax(np.nanmedian(med[:,70:300],axis=1))
    W=ll[0][row]
    assert all(np.allclose(W,j[row],equal_nan=True) for j in ll)
    print('visit',v,'trace center',row,'total',len(T),'stage 2 spectral range',np.nanmin(W),np.nanmax(W))
    assert len(T)==440 and np.all(np.diff(T)>0)
    for h,acc in all_rows.items():
        cut=slice(row-h,row+h+1)
        M=integr_ok[:,cut,:].all(axis=(0,1))
        F=S[:,cut,:].sum(axis=1)
        a=[T]
        for name,(lo,hi) in band.items():
            select=M&(lo<=W)&(W<=hi)
            assert select.sum()>1
            w=W[select]
            assert np.all(np.diff(w)>0)
            flux=np.trapezoid(F[:,select]/w**2,w,axis=1)
            m=np.median(flux)
            assert m>0
            print(h,name,select.sum(),f'{m:.8g}',f'{np.std(flux/m):.5g}')
            a.append(flux)
        acc.append(np.stack(a,axis=1))
for k,b in all_rows.items():
    A=np.vstack(b);A[:,0]=24*(A[:,0]-A[0,0])
    assert np.all(np.diff(A[:,0])>0)
    np.savetxt(f'lc-cal-{2*k+1}.csv',np.column_stack([np.repeat([0,1],440),A]),delimiter=',',
               header='visit,hour,'+','.join(band),comments='')
