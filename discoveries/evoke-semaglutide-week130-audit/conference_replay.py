#!/usr/bin/env python3
"""Public aggregate replay. Python standard library; --pdf uses PyMuPDF."""
import math
import sys

def tp(t, df):
    # Numerically integrate the two-sided Student t tail with Simpson's rule.
    k=math.exp(math.lgamma((df+1)/2)-math.lgamma(df/2))/math.sqrt(df*math.pi)
    a=abs(t)
    n=8192
    h=(40-a)/n
    dens=lambda x: k*math.exp(-(df+1)/2*math.log1p(x*x/df))
    return 2*h/3*sum((1 if i in (0,n) else (4 if i%2 else 2))*dens(a+i*h) for i in range(n+1))

def welch(delta, sem_t, sem_c, nt, nc):
    vt,vc=sem_t**2,sem_c**2
    df=(vt+vc)**2/(vt*vt/(nt-1)+vc*vc/(nc-1))
    t=delta/math.sqrt(vt+vc)
    p=tp(t,df)
    try:
        from scipy.stats import t as scipy_t
    except ImportError:
        pass
    else:
        assert abs(p-2*scipy_t.sf(abs(t),df))<1e-8
    return t,df,p

source=[
  ('EVOKE', 135.74, (200.65-135.74)/10, (186.84,193.75), (186.29,192.87),460,492,928,927),
  ('EVOKE+',129.94, (203.46-129.94)/10, (175.51,182.22), (184.39,191.66),433,448,976,977),
]
if len(sys.argv)>1:
    assert len(sys.argv)==3 and sys.argv[1]=='--pdf'
    import fitz
    from hashlib import sha256
    assert sha256(open(sys.argv[2],'rb').read()).hexdigest()=='f8e9a2a7a670b10eca6169e9f0a73f5d96556fc98611b20da0aa0c56a3efe8b0'
    with fitz.open(sys.argv[2]) as doc:
        page=doc[22]
        paths=page.get_drawings()
        for row,x,tick in zip(source,[243.67,580.87],[91.18,428.73]):
            _,zero,slope,tx,cx,*_=row
            for col,ends in [(0.,tx),(.78,cx)]:
                bars=[d['rect'] for d in paths if d['type']=='s' and abs(d['color'][0]-col)<.0001 and d['color'][1]>0 and abs(d['rect'].x0-x)<.06 and d['rect'].width<.06 and 3<d['rect'].height<16]
                assert len(bars)==1
                assert max(abs(bars[0].y0-ends[0]),abs(bars[0].y1-ends[1]))<.011
            yl=[d['rect'].y0 for d in paths if d['type']=='s' and d['color']==(0,0,0) and abs(d['rect'].x0-tick)<.20 and 2<d['rect'].width<4 and 125<d['rect'].y0<206]
            assert len(yl)==5 and abs(min(yl)-zero)<.011 and abs(max(yl)-(zero+10*slope))<.011
        page=doc[23]
        d=page.get_drawings()
        af=(211.56-117.63)/100
        fx=504.74  # printed 156-week tick, not the final curve segment
        def curves(color):
            return [(a,b) for run in d if len(run['items'])>40 and run['type']=='s' and run['color'] and round(run['color'][0],2)==color
                    for typ,a,b,*_ in run['items'] if typ=='l' and abs(a.y-b.y)<.002
                    and min(a.x,b.x)<fx<max(a.x,b.x)]
        got=[]
        for color in (0.,.78):
            cs=curves(color)
            assert len(cs)==1
            got.append((211.56-cs[0][0].y)/af)
        assert all(abs(a-b)<.02 for a,b in zip(got,[62.27,63.44]))
        print('At the printed week-156 tick, chart values %:',*[round(a,2) for a in got])
        print('Official slide vector data independently validated.')

for name,zero,slope,tx,cx,nt,nc,Nt,Nc in source:
    mt=(zero-sum(tx)/2)/slope
    mc=(zero-sum(cx)/2)/slope
    st,sc=(tx[1]-tx[0])/(2*slope),(cx[1]-cx[0])/(2*slope)
    d=mt-mc
    t,df,p=welch(d,st,sc,nt,nc)
    print(f'CTAD {name}: {nt}/{nc} change {mt:.4f}/{mc:.4f}, SE {st:.4f}/{sc:.4f}; diff {d:+.4f}; t {t:+.4f}, df {df:.2f}, p {p:.5f}')
    print(f'  all-randomized hypothetical offsets to tip to zero: treatment only {-d/(1-nt/Nt):+.4f}; symmetric +/- {d/(2-nt/Nt-nc/Nc):+.4f}')
    if name=='EVOKE+':
        # Conservative independent reading box allowing +/- 0.05 score points
        # on both the difference and each SE relative to vector extraction.
        tmax=(d+.05)/math.hypot(st-.05,sc-.05)
        pmin=math.erfc(tmax/math.sqrt(2))
        print(f'  conservative normal-tail lower bound under reading box: {pmin:.5f}')
        assert pmin>.02

print('Author-uploaded manuscript stated SEMs, literal:',welch(11.25-9.9,7.5,6.6,448,433))
print('If those numbers are instead SDs:',welch(11.25-9.9,7.5/math.sqrt(448),6.6/math.sqrt(433),448,433))

print(f'CTAD conversion event fractions: {717/1369:.4%} vs {757/1377:.4%}; reported time-to-event HR 0.96 [0.86,1.06].')
