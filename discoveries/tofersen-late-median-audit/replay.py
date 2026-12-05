from PIL import Image
import numpy as np
from pathlib import Path
import urllib.request
import hashlib
from collections import Counter
URL='https://cdn.ncbi.nlm.nih.gov/pmc/blobs/749f/12723595/9f646187e577/jamaneurol-e254946-g002.jpg'
def read(fn='km.jpg'):
    p=Path(fn)
    if not p.exists():
        with urllib.request.urlopen(URL,timeout=60) as r:p.write_bytes(r.read())
    assert hashlib.sha256(p.read_bytes()).hexdigest()=='a15b7f69a6f891b6e7d9814333670c5328349448fc2f7158f30b1e1aa40f4b37'
    a=np.array(Image.open(p)).astype('int16')
    assert a.shape==(3317,3892,3)
    return a
def groups(v):
    return [s for s in np.split(v,np.where(np.diff(v)>1)[0]+1) if len(s)]
def axis(a):
    b=(a.max(axis=2)-a.min(axis=2)<12)&(a.max(axis=2)<220)
    rows=np.flatnonzero(b[1860:2840,2290:3840].sum(axis=1)>1000)+1860
    gg=groups(rows)
    assert len(gg)==6
    ys=np.array([np.mean(g) for g in gg])
    z=np.flatnonzero(b[1900:2810,2245:2280].sum(axis=0)>700)+2245
    x0=np.mean(z)
    rr=round(ys[-1])
    xx=np.flatnonzero(b[rr-1:rr+2,2245:3860].sum(axis=0)>=2)+2245
    tt=np.flatnonzero(b[rr+3:rr+14,2258:3860].sum(axis=0)>=8)+2258
    ticks=np.array([np.mean(g) for g in groups(tt)])
    assert len(ticks)==12,ticks
    dx,x0=np.polyfit(list(range(0,261,26))+[276],ticks,1)
    x276=x0+276*dx
    slope,bias=np.polyfit(ys,np.linspace(1,0,6),1)
    return x0,x276,slope,bias
def main(fn='km.jpg'):
    a=read(fn)
    x0,x276,sl,bi=axis(a)
    print('axis',x0,x276,sl,bi)
    R,G,B=np.moveaxis(a,2,0)
    early=(R>195)&(G<130)&(B<100)&(R-G>95)
    delayed=(R<45)&(G<110)&(B<115)&(G-R>7)&(B-R>7)
    cols=np.arange(round(x0),round(x276)+1); weeks=(cols-x0)*276/(x276-x0)
    ylo,yhi=1864,2800
    def plateau_x(mask,xlo,xhi,ylo_,yhi_):
        # Vertical median of x-column medians, robust to isolated censor ticks.
        rr=[]
        for x in range(xlo,xhi):
            v=np.flatnonzero(mask[ylo_:yhi_,x])+ylo_
            if len(v)>=4:rr.append(np.median(v))
        return np.median(rr)
    def plateau_y(mask,xlo,xhi,ylo_,yhi_):
        # Independent estimate using horizontal run length histogram.
        mm=mask[ylo_:yhi_,xlo:xhi]
        s=np.array([len(max(groups(np.flatnonzero(row)),key=len,default=[])) for row in mm])
        return np.mean(np.flatnonzero(s>=.9*s.max()))+ylo_
    xmid=[int(x0+t*(x276-x0)/276) for t in [220,232,257,262]]
    ranges=[(xmid[0],xmid[1],2325,2360),(xmid[2],xmid[3],2490,2535)]
    ests=[]
    for method in [plateau_x,plateau_y]:
        before,after=[sl*method(early,*r)+bi for r in ranges]
        block=early[2370:2470,int(x0+245*(x276-x0)/276):int(x0+260*(x276-x0)/276)]
        cols0=np.flatnonzero(block.sum(axis=0)>=95)+int(x0+245*(x276-x0)/276)
        xp=np.median(cols0)
        if method==plateau_y:
            xb=[];xa=[]
            for y in range(2340,2347):
                runs=groups(np.flatnonzero(early[y,3100:3750])+3100)
                xb.append(max(runs,key=len)[-1])
            for y in range(2503,2510):
                runs=groups(np.flatnonzero(early[y,3700:3810])+3700)
                xa.append(max(runs,key=len)[0])
            xp=(np.median(xa)+np.median(xb))/2
        event=(xp-x0)*276/(x276-x0)
        assert abs(event-253.6)<.2
        print(method.__name__,f'week={event:.3f}',f'S(before)={before:.6f}',f'S(after)={after:.6f}',f'ratio={after/before:.6f}')
        matches=[(n,e) for n in range(2,5) for e in range(1,n) if abs((n-e)/n-after/before)<.012]
        assert matches==[(3,1)],matches
        assert before>.5>after
        assert not early[2390:2460,3730:3850].any()
        ests.append((before,after))
    assert np.max(abs(np.asarray(ests[0])-np.asarray(ests[1])))<.002
    # The two horizontal sections within week 192, sufficiently before any late ambiguity.
    x192=int(x0+192*(x276-x0)/276)
    l=x192-40;r=x192-10
    pre=sl*plateau_y(early,l,r,2320,2360)+bi
    pla=sl*plateau_y(delayed,l,r,2535,2575)+bi
    print(f'S(192 weeks): early {pre:.5f}, delayed {pla:.5f}; descriptive difference {pre-pla:.5f}')
    # Compare two readings of printed subgroup table (visual transcription and optional OCR).
    times=list(range(0,261,26))+[276]
    arms={
     'delayed':([36,36,27,20,20,17,9,14,9,9,3,0],[20,19,18,15,15,13,11,11,8,8,3,0],[16,13,9,5,5,4,3,3,1,1,0,0]),
     'early':([72,65,57,47,47,44,42,40,28,24,8,0],[34,31,31,31,31,30,29,28,21,20,6,0],[38,34,26,23,16,14,13,12,7,4,2,0]),
    }
    results=[]
    for arm,(all_,slow,fast) in arms.items():
        for t,a,b,c in zip(times,all_,slow,fast):
            if a!=b+c:results.append((arm,t,a,b,c,b+c))
    print('Non-additive rows (arm, week, printed overall, slow, fast, subgroup sum):',results)
    assert results==[('delayed',26,36,19,13,32),('delayed',156,9,11,3,14),('early',78,47,31,23,54)]
    assert arms['delayed'][0][6:8]==[9,14]
    print('Median without 253.6-week final event, holding preceding curve and all other observations fixed: not reached.')
if __name__=='__main__':
    import sys
    main(*sys.argv[1:])
