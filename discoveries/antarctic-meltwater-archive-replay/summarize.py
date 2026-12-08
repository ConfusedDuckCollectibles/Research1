from collections import defaultdict
from statistics import mean, median
import zipfile,json,re,datetime
rows=json.load(open('full-metrics.json'))
with zipfile.ZipFile('Data.zip') as z:
 d=sorted(m[1] for n in z.namelist() if (m:=re.fullmatch(r'Data/Level_0/LF_(\d{8}).tif',n)))
def season(x):
 return int(x[:4])-(x[4:6]<'08')
Y=defaultdict(list)
for x in d:Y[season(x)].append(x)
assert len(Y)==23 and set(map(len,Y.values()))=={20}
data={r[0]:r[1:] for r in rows}
by_year=defaultdict(list); by_slot=defaultdict(list)
for y,ds in Y.items():
 for j,t in enumerate(ds,1):
  if t in data:
   a,b=data[t];by_year[y].append((j,t,a,b));by_slot[j].append((a,b))
maxes=[]
for year,rs in by_year.items():
 raw=max(rs,key=lambda x:x[2]); post=max(rs,key=lambda x:x[3]);
 ma,mb=raw[2],post[3]
 maxes.append((year,raw[1],post[1],ma,mb,post[0]-raw[0]))
pop=[len(x) for x in by_slot.values()]
assert min(pop)==23
for j,r in sorted(by_slot.items()):
 print('bin',j,len(r),*(mean(v[k] for v in r) for k in (0,1)))
print('years',len(maxes),'comparisons',len(rows))
print('avg maxima',*(mean(x[k] for x in maxes) for k in (3,4)))
print('relative decline of mean',1-mean(x[4] for x in maxes)/mean(x[3] for x in maxes))
print('median decline',median(1-x[4]/x[3] for x in maxes))
print('timing differences',[(x[0],x[1],x[2],x[5]) for x in maxes if x[5]])
print('all maxima',maxes)
