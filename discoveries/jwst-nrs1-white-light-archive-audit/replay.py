"""Hash-pinned MAST audit. Python 3.12, numpy 2.3.5, astropy 8.0.3."""
import argparse, hashlib, json, re, urllib.request, urllib.parse
from pathlib import Path
import numpy as np
from astropy.io import fits

ROOT = Path(__file__).resolve().parent
def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()

def fetch(entry, data, download):
    name=entry['name']
    if not re.fullmatch(r'[A-Za-z0-9_.-]+',name): raise ValueError(name)
    target=data/name
    if not target.exists() and download:
        url='https://mast.stsci.edu/api/v0.1/Download/file?uri='+urllib.parse.quote('mast:JWST/product/'+name,safe=':/')
        part=target.with_suffix(target.suffix+'.part')
        got=0
        with urllib.request.urlopen(url,timeout=120) as src, part.open('wb') as dst:
            while block:=src.read(1024*1024):
                got+=len(block)
                if got>entry['size']: raise ValueError('Archive file exceeds pinned size: '+name)
                dst.write(block)
        if got!=entry['size'] or digest(part)!=entry['sha256']: raise ValueError('Archive bytes changed: '+name)
        part.rename(target)
    if target.stat().st_size!=entry['size'] or digest(target)!=entry['sha256']:
        raise ValueError('Archive bytes changed: '+name)
    return target

def quantile(z):
    return np.nanquantile(z,[.05,.5,.95]).tolist()

def visit(v,data,download,spectral):
    w=fetch(v['white'],data,download)
    d=np.genfromtxt(w,comments='#',skip_header=sum(s.startswith('#') for s in w.read_text().splitlines()),names=True)
    out={'target':v['target'],'observation':v['observation']}
    for detector in ['NRS1','NRS2']:
        z=d['whitelight_flux_'+detector]
        z=z[np.isfinite(z)]
        out[detector]={'n':len(z),'q05_q50_q95':quantile(z),'negative_fraction':float(np.mean(z<0))}
    if spectral and v.get('x1d'):
        out['x1d']=[]
        for entry in v['x1d']:
            p=fetch(entry,data,download)
            with fits.open(p) as f:
                h=f[0].header
                a=f['EXTRACT1D'].data
                F=np.asarray(a['FLUX'],dtype=float)
                q=np.nanquantile(F,[.05,.95],axis=0);span=q[1]-q[0]
                i=int(np.nanargmax(span))
                e=np.nanmedian(a['FLUX_ERROR'],axis=0)
                t=a['TDB-MID'];clock=d['BJD_TDB_NRS1']
                ix=np.clip(np.searchsorted(clock,t),0,len(clock)-1)
                lo=np.maximum(0,ix-1)
                ix=np.where(abs(clock[lo]-t)<abs(clock[ix]-t),lo,ix)
                if np.max(abs(clock[ix]-t))>1e-8 or len(set(ix))!=len(ix):raise ValueError('Barycentric clocks disagree')
                white=d['whitelight_flux_NRS1'][ix]
                remaining=np.nansum(np.delete(F,i,axis=1),axis=1)
                row={'file':p.name,'cal_ver':h['CAL_VER'],'crds_ctx':h['CRDS_CTX'],'n':len(F),
                  'channel':i,'max_reported_error_channel':int(np.nanargmax(e)),'median_wavelength_um':float(np.nanmedian(a['WAVELENGTH'][:,i])),
                  'dq_values':np.unique(a['DQ'][:,i]).astype(int).tolist(),'channel_span':float(span[i]),
                  'channel_span_to_median':float(span[i]/np.nanmedian(span)),'channel_error_to_median':float(e[i]/np.nanmedian(e)),
                  'correlation_to_white':float(np.corrcoef(white,F[:,i])[0,1]),
                  'white_max_abs_reconstruction_gap':float(np.max(abs(white-np.nansum(F,axis=1)))),
                  'sum_without_channel_q':quantile(remaining)}
                if not (.9999999<row['correlation_to_white'] and 3.0175<row['median_wavelength_um']<3.0192 and row['dq_values']==[0]
                        and row['channel']==row['max_reported_error_channel'] and row['channel_span_to_median']>1e6):raise ValueError(row)
                out['x1d'].append(row)
    return out

def trace(m,data,download):
    p={k:fetch(v,data,download) for k,v in m.items()}
    with fits.open(p['rateints']) as r,fits.open(p['calints']) as a,fits.open(p['crfints']) as b,fits.open(p['x1d']) as f:
        ximg=a['SCI'].data;yimg=b['SCI'].data
        _,y,x=map(int,np.unravel_index(np.nanargmax(abs(ximg)),ximg.shape))
        h=a['SCI'].header;rx=x+h['SLTSTRT1']-1;ry=y+h['SLTSTRT2']-1
        X=f['EXTRACT1D'].data
        ids=X['INT_NUM']; clock=X['TDB-MID']
        clock_gaps={}
        for key, product in [('rateints',r),('calints',a),('crfints',b),('x1dints',f)]:
            timing=product['INT_TIMES'].data
            if not np.array_equal(ids,timing['integration_number']):
                raise ValueError('Integration numbers differ: '+key)
            gap=float(np.max(abs(clock-timing['int_mid_BJD_TDB'])))
            if not np.isfinite(gap) or gap>1e-8:
                raise ValueError('Integration clocks differ: '+key)
            clock_gaps[key]=gap
        if len(np.unique(ids))!=len(ids) or any(len(ids)!=product['SCI'].shape[0] for product in (r,a,b)):
            raise ValueError('Integration identifiers do not map one-to-one onto the images')
        a0=ximg[:,y,x]; raw=r['SCI'].data[:,ry,rx]
        x1=X['FLUX'][:,x]
        cal_dq=a['DQ'].section[:,y,x]; crf_dq=b['DQ'].section[:,y,x]
        flat_bit=1<<25
        flat_retained=bool(np.all((cal_dq&flat_bit)!=0) and np.all((crf_dq&flat_bit)!=0))
        ratios=[]
        for dx in [-1,0,1]:
            ratios.append(float(np.nanmedian(a['VAR_RNOISE'].data[:,y,x+dx]/r['VAR_RNOISE'].data[:,ry,rx+dx])))
        same=bool(np.array_equal(a0,yimg[:,y,x],equal_nan=True))
        residual=quantile(x1-a0.astype(float)*1e6)
        assert x==231 and y==17 and same and flat_retained and (X['DQ'][:,x]==0).all() and 0<residual[0]<residual[2]<.1
        return {'cal_xy_zero_based':[x,y],'detector_xy_zero_based':[rx+r[0].header['SUBSTRT1']-1,ry+r[0].header['SUBSTRT2']-1],
          'rate_units':r['SCI'].header['BUNIT'],'cal_units':a['SCI'].header['BUNIT'],'rate_q':quantile(raw),'cal_q':quantile(a0),
          'integration_number_first_last':[int(ids[0]),int(ids[-1])],'integration_count':len(ids),
          'integration_max_abs_clock_gap_days':clock_gaps,'cal_dq_values':np.unique(cal_dq).astype(int).tolist(),
          'crf_dq_values':np.unique(crf_dq).astype(int).tolist(),'cal_crf_dq_identical':bool(np.array_equal(cal_dq,crf_dq)),
          'cal_crf_science_identical':same,'unreliable_flat_retained_in_crfints':flat_retained,
          'x1d_dq_values':np.unique(X['DQ'][:,x]).astype(int).tolist(),'x1d_minus_converted_cal_pixel_q_jy':residual,
          'x1d_to_pixel_correlation':float(np.corrcoef(x1,a0)[0,1]),'read_noise_variance_scale_dx_minus1_0_plus1':ratios}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data',type=Path,default=Path('mast-inputs'))
    p.add_argument('--download',action='store_true')
    p.add_argument('--mode',choices=['white','spectra','upstream','all'],default='white')
    a=p.parse_args();a.data.mkdir(parents=True,exist_ok=True)
    m=json.loads((ROOT/'manifest.json').read_text())
    out={}
    if a.mode in ['white','spectra','all']:
        out['visits']=[visit(v,a.data,a.download,a.mode!='white') for v in m['visits']]
    if a.mode in ['upstream','all']:
        out['upstream']=trace(m['upstream'],a.data,a.download)
    print(json.dumps(out,indent=2,allow_nan=False))
if __name__=='__main__':main()
