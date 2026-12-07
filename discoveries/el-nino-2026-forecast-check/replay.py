from statistics import mean
import csv
from calendar import monthrange

def csvrows(f):return list(csv.DictReader(z for z in open(f) if not z.startswith('#')))
P={}
x={}
for line in open('monthly.txt'):
 t=line.split()
 if t and t[0].isdigit() and (int(t[0]),int(t[1]))<=(2026,11):
  y,m=map(int,t[:2]);x[y,m]=(float(t[-2]),float(t[-1]))
P['CPC OI']=x
x={}
for z in csvrows('era-nino.csv'):
 y,m=map(int,z['month'].split('-')[:2]);
 if (y,m)<=(2026,10):x[y,m]=(float(z['sst']),float(z['ano_91-20']))
P['ERA5']=x
x={}
for z in open('ersst.txt'):
 t=z.split()
 if len(t)==13 and t[0].isdigit():
  y=int(t[0])
  for m,v in enumerate(t[1:],1):
   w=float(v)
   if w>-90 and (y,m)<=(2026,11):x[y,m]=(w,0.)
P['ERSST6']=x
for name,x in P.items():
 c={m:mean(x[y,m][0] for y in range(1991,2021)) for m in range(1,13)}
 anom={xkey:x[xkey][0]-c[xkey[1]] for xkey in x}
 for m in range(7,12):
  if (2026,m) in anom:
   print(name,m,round(c[m],4),round(anom[2026,m],4),round(x[2026,m][1],4))
 if name!='ERSST6':
  print('calendar rebasing max delta 2026',max(abs(anom[y,m]-x[y,m][1]) for y,m in x if y==2026))
 for end in (10,11):
  means=sorted((mean(anom[y,m] for m in range(end-2,end+1)),y)
               for y,j in x if j==end and all((y,m) in anom for m in range(end-2,end+1)))
  print(name,'ends',end,'top',means[-3:])
era=csvrows('era-global.csv');total=0;ndays=0
thing=[]
for r in era:
 y,m=map(int,r['month'].split('-')[:2])
 if y==2026 and m<=10:
  d=monthrange(y,m)[1];v=float(r['ano_91-20']);total+=v*d;ndays+=d;thing.append(v)
print('ytd',ndays,total/ndays,mean(thing),total/ndays+.88)
for target in (1.5,1.56,1.5579,1.6115,1.5994):
 q=((target-.88)*365-total)/(365-ndays)
 print('target',target,'novdec vs 91-20',q,'preindustrial',q+.88)
print("October 1991–2020",next(r["ano_91-20"] for r in era if r["month"]=="2026-10-01"))
print("C3S 2026 range",[r for r in csvrows("c3s-pred.csv") if r["year"]=="2026"][0])
w=next(line.split() for line in open("weekly.txt") if line.split() and line.split()[0]=="02DEC2026")
print("CPC week centered December 2 Niño3.4",w[6])
