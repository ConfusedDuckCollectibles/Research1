"""Cold outbreak ranking with grid cells, distinct dates, separated outbreaks and annual blocks."""
from pathlib import Path
from datetime import date,timedelta
from collections import Counter
from re import findall
import numpy as np
from scipy.stats import linregress, kendalltau

def fetch_read(f):
    y=int(f.stem)
    n=(date(y+1,1,1)-date(y,1,1)).days if y<2023 else 31
    s=f.read_text()
    assert f'air.air[{n}][1][2][144]' in s and 'air.level[1]\n500.0' in s and 'air.lat[2]\n37.5, 35.0' in s
    data=[]
    for i,r in enumerate(s.splitlines()):
        if not r.startswith('['):continue
        idx,lev,lat=map(int,findall(r'\[(\d+)\]',r.split(',')[0]))
        assert (idx,lev,lat)==(len(data)//2,0,len(data)%2)
        d=np.fromstring(r.split(',',1)[-1],sep=',')
        assert len(d)==144 and np.all((d>180)&(d<290))
        data.append(d)
    assert len(data)==2*n
    return np.asarray(data).reshape(n,2,144)-273.15, np.array([date(y,1,1)+timedelta(days=i) for i in range(n)])

allfiles=sorted(Path('ncep').glob('*.ascii'))
assert [int(x.stem) for x in allfiles]==list(range(1982,2024)),[x.stem for x in allfiles]
raw,dates=map(np.concatenate,zip(*(fetch_read(p) for p in allfiles)))
assert len(raw)==(date(2023,2,1)-date(1982,1,1)).days
mask=np.array([d.month==1 for d in dates]); years=np.arange(1982,2024)
lon=2.5*np.arange(144)
epoch=lambda r:(r.year-1982)//14
agg=lambda vals:tuple(Counter(epoch(v) for v in vals)[j] for j in range(3))
for seasonal in [False,True]:
 for lat in [35.,36.,37.5]:
    tt=raw[:,0]*(lat-35)/2.5+raw[:,1]*(37.5-lat)/2.5
    x,d=(tt[mask],dates[mask]) if seasonal else (tt,dates)
    print('Stratum', 'January' if seasonal else 'all available dates', 'at',lat)
    winner=x.argmin(0)
    cells=np.argsort(x.min(0),kind='stable')
    dy=x.min(1)
    ordered=np.argsort(dy,kind='stable')
    k=10
    print('  per-cell top 10 epoch counts:',agg(d[winner[cells[:k]]]),'distinct dates',len(set(d[winner[cells[:k]]])))
    print('  per-cell winning dates',[(str(d[winner[i]]),float(lon[i]),round(float(x[winner[i],i]),3)) for i in cells[:k]])
    print('  one-min-per-day top 10 epoch counts:',agg(d[ordered[:k]]))
    for gap in (3,7,14):
        episodes=[]
        for i in ordered:
            if all(abs((d[i]-d[j]).days)>gap for j in episodes):
                episodes.append(i)
                if len(episodes)==30:break
        print('  separation days',gap,'coldest time-separated candidates by period, top 10',agg(d[episodes[:10]]),'top 20',agg(d[episodes[:20]]))
    yearly=np.array([np.min(dy[[v.year==y for v in d]]) for y in years])
    fit=linregress(years,yearly)
    print('  Jan-2023 storm daily min and rank in stratum',float(tt[(dates==date(2023,1,24))].min()),int((dy<tt[(dates==date(2023,1,24))].min()).sum()+1))
    print('  Annual minima mean per period',np.round(yearly.reshape(3,14).mean(1),3).tolist(),
          'OLS C/decade and p:',round(fit.slope*10,4),round(fit.pvalue,5),'Kendall p',round(kendalltau(years,yearly).pvalue,5))
    print('  Annual days below -39 per period:',[int(sum((v.year-1982)//14==e and z<-39 for v,z in zip(d,dy))) for e in range(3)])

# Independent scalar January reconstruction. Per-day values and interpolation are
# formed from Python lists, then windowed by exclusion over a mutable date map.
tt=raw[mask]; ds=list(dates[mask])
daily={t:min(0.4*float(a)+0.6*float(b) for a,b in zip(ab[0],ab[1])) for t,ab in zip(ds,tt)}
daily2=daily.copy(); picked=[]
for _ in range(10):
    day=min(daily2,key=lambda t:(daily2[t],t))
    picked.append(day)
    daily2={t:score for t,score in daily2.items() if abs((day-t).days)>7}
assert agg(picked)==(3,2,5)
print('Independent scalar January replay (7-day window) =',agg(picked))
