import numpy as np
from PIL import Image
a={i:np.asarray(Image.open(f'gr{i}.jpg'),dtype=np.int16) for i in [2,3]}
cfg={
 'local':(2,578.5,2180.0,24.,15.0,809.75,(300,816),None),
 'pfs':(3,578.5,2180.5,30.,100.25,895.0,(94,862),(1130,1240,416,660)),
 'os':(3,578.0,2180.5,30.,1574.75,2370.75,(1566,2330),(1228,1322,1740,1830)),
}
def trace(kind,arm,off=0,shift=0,method=0):
    i,x0,x1,tend,y1,y0,yr,mask=cfg[kind]
    x0+=shift; y1+=shift;y0-=shift
    xend=24 if kind=='pfs' else tend
    xx=np.arange(round(x0),round(x0+(x1-x0)*xend/tend)+1)
    pp=a[i][yr[0]:yr[1],xx]
    if arm=='I':
        hit=(pp[:,:,2]-pp[:,:,0]>45+off)&(pp[:,:,1]-pp[:,:,0]>35+off)
    else:
        hit=(pp[:,:,0]-pp[:,:,1]>90+off)&(pp[:,:,0]-pp[:,:,2]>90+off)
    if mask:
        l,r,iy,cy=mask
        hit[:(iy if arm=='I' else cy)-yr[0],(xx>=l)&(xx<=r)]=False
    ys=[]
    for j,x in enumerate(xx):
        y=np.flatnonzero(hit[:,j])
        if method and 3<j<len(xx)-3 and len(y):
            cnt=hit[:,j-3:j+4].sum(axis=1)
            y1s=y[cnt[y]>=3]
            if len(y1s):y=y1s
        ys.append(np.median(y)+yr[0] if len(y) else np.nan)
    y=np.asarray(ys)
    sel=np.isfinite(y)
    first=0 if kind=='local' else 1
    z0=0 if first else 1
    v=np.interp(xx,xx[sel],y[sel],left=(y1 if first else y0))
    v=np.clip((y0-v)/(y0-y1),0,1)
    if method==0:
        # reduce fluctuations caused by JPEG and tick strokes; preserve steps.
        w=np.pad(v,(4,4),mode='edge')
        v=np.median(np.lib.stride_tricks.sliding_window_view(w,9),axis=1)
    return (xx-x0)/(x1-x0)*tend,v

def half(h,curves):
    time=np.linspace(0,h,24001)
    Y={k:np.interp(time,t,y) for k,(t,y) in curves.items()}
    integral=lambda y: float(np.trapezoid(y,time))
    print(f'\n{h} months  |  site rates')
    for arm in ['I','C']:
        os=Y['os',arm];pf=Y['pfs',arm];l=Y['local',arm]; non=1-pf-l
        print(arm,'PFS',pf[-1],'OS',os[-1],'local',l[-1], 'OS-PFS',(os-pf)[-1],
              'failure minus LRR',non[-1], 'areas before/after/overall',
              *(integral(k) for k in (pf,os-pf,os)), 'area nonlocal',integral(non),'area local',integral(l))

if __name__=='__main__':
    import itertools
    for cfg0 in [(0,0,0),(15,-1,1),(-15,1,1)]:
        print('cfg',cfg0)
        paths={(k,g):trace(k,g,*cfg0) for k,g in itertools.product(cfg,['I','C'])}
        for h in [6,12,18,24]:half(h,paths)
