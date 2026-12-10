import pandas as pd
import numpy as np
from scipy.linalg import lstsq
import sys
r=pd.read_csv('recruit.csv').set_index('year').sort_index()
p=pd.read_csv('main-pH_annual_values_2023.csv',encoding='utf-8-sig').set_index('Year').sort_index()
t=pd.read_csv('main-dfa_trend.csv').set_index('t').sort_index()
assert list(r.index)==list(range(1975,2025))
assert list(p.index)==list(range(1970,2024))
df=pd.DataFrame({'y':np.log(r.totalr/r.mat_total.shift(5)), 'pH':p['Bristol Bay mean'].rolling(5).mean(),'t1':t.estimate.shift(4)},index=range(1980,2024))
assert len(df.dropna())==44
if len(sys.argv)>1:
    source=pd.read_csv(sys.argv[1]).set_index('year')
    iy=source.index
    assert np.max(np.abs(source['log_R_S']-df.loc[iy,'y']))<1e-14
    assert np.max(np.abs(source['bay_pH_ma5']-df.loc[iy,'pH']))<1e-14
df['year']=df.index-2000
df['h']=(df.pH-7.95)*100
df['h2']=df.h**2
df['lagy']=df.y.shift(1)
df['hinge']=np.minimum(0,(df.pH-7.98)*100)
models=[[],['year'],['h'],['h','h2'],['year','h'],['t1'],['lagy'],['lagy','h'],['lagy','year'],['lagy','year','h'],['hinge'],['lagy','hinge'],['lagy','year','hinge']]
def design(d,cols):
 return np.column_stack([np.ones(len(d)),d[cols].to_numpy()])
def predict(fit,eval,cols):
 x=design(fit,cols); e=design(eval,cols)
 beta,*_=lstsq(x,fit.y.to_numpy()); v=e@beta
 assert np.allclose(v,e@np.linalg.pinv(x)@fit.y.to_numpy())
 return v
for start in (1981,2000):
 d=df.loc[start:]; sst=sum((d.y-d.y.mean())**2)
 print('incalendar',start,'n',len(d), 'ph,year corr',d.h.corr(d.year))
 for m in models:
    ins=1-sum((d.y-predict(d,d,m))**2)/sst
    print(m, 'insample r2', round(ins,4))
for first in (2000,2010,2015):
 print('rolling prediction start',first)
 sels=list(range(first,2024))
 for m in models:
    e=np.asarray([float((df.loc[[i]].y-predict(df.loc[1981:i-1],df.loc[[i]],m)).iloc[0]) for i in sels])
    print(m,'rmse',round(np.sqrt(e@e/len(e)),4))
