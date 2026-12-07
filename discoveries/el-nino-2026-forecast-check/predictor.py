import numpy as np,csv
from calendar import monthrange
from statistics import mean
def rows(f):return csv.DictReader(z for z in open(f) if not z.startswith('#'))
era={tuple(map(int,r['month'].split('-')[:2])):float(r['ano_91-20']) for r in rows('era-global.csv')}
nino={tuple(map(int,r['month'].split('-')[:2])):float(r['ano_91-20']) for r in rows('era-nino.csv')}
def g(y,M,D):
 if D:
  w=[monthrange(y,m)[1] for m in M]
 else:w=[1]*len(M)
 return sum(era[y,m]*d for m,d in zip(M,w))/sum(w)
data={y:(g(y,(8,9,10),True),mean(nino[y,m] for m in (8,9,10))) for y in range(1979,2027)}
Y={y:g(y,(11,12),True) for y in range(1979,2026)}
def pred(y,n,drop=()):
 if n==0:return data[y][0]
 tr=[j for j in range(1979,y) if j not in drop]
 A=np.array([[1,*data[j][:n]] for j in tr])
 b=np.linalg.lstsq(A,np.array([Y[j] for j in tr]),rcond=None)[0]
 return np.array([1,*data[y][:n]])@b
A0=g(2026,tuple(range(1,11)),True);n0=304; n1=61
annual=lambda pred0:(A0*n0+pred0*n1)/(n0+n1)+.88
for model in (0,1,2):
 pred0=pred(2026,model)
 err=np.array([Y[y]-pred(y,model) for y in range(1999,2026)])
 qs=np.quantile(err,[.05,.95])
 print(model,'val novel',data[2026],'historical max',max(v[1] for y,v in data.items() if y<2026),'ND',pred0,'annual',annual(pred0),'RMSE',np.sqrt(np.mean(err**2)),'MAE',np.mean(abs(err)),[annual(pred0+r) for r in qs])
 if model==2:
  for drop in ((1982,),(1997,),(2015,),(1982,1997,2015)):
   print('omit',drop,'annual',annual(pred(2026,model,drop)))

# Sensitivity: train the same two-predictor model using ERSSTv6 rather than ERA5 Niño3.4.
ers={}
for row in open("ersst.txt"):
    z=row.split()
    if len(z)==13 and z[0].isdigit():
        for m,v in enumerate(z[1:],1):
            if float(v)>-90:ers[int(z[0]),m]=float(v)
refs={m:mean(ers[y,m] for y in range(1991,2021)) for m in (8,9,10)}
data={y:(g(y,(8,9,10),True),mean(ers[y,m]-refs[m] for m in (8,9,10))) for y in range(1979,2027)}
errs=np.array([Y[y]-pred(y,2) for y in range(1999,2026)])
print("ERSSTv6 two-predictor, annual estimate / RMSE / 2026 predictor / prior max",
      round(annual(pred(2026,2)),6),round(float(np.sqrt(np.mean(errs**2))),6),
      round(data[2026][1],6),round(max(a[1] for y,a in data.items() if y<2026),6))
