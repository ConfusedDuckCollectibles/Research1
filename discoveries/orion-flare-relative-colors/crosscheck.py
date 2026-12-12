"""Independent standard-library CSV / normal-equations replay."""
from itertools import product
from zipfile import ZipFile
import csv
import io
import sys

def coefficients(features, values):
    n=len(features[0])
    a=[[sum(row[i]*row[j] for row in features) for j in range(n)]+
       [sum(row[i]*v for row,v in zip(features,values))] for i in range(n)]
    for i in range(n):
        pivot=max(range(i,n),key=lambda j:abs(a[j][i]))
        a[i],a[pivot]=a[pivot],a[i]
        scale=a[i][i]
        a[i]=[x/scale for x in a[i]]
        for j in range(n):
            if j!=i:
                mul=a[j][i]
                a[j]=[x-mul*y for x,y in zip(a[j],a[i])]
    return [r[-1] for r in a]
def run(reader,t0,h,p,k):
    dates=[(t-t0)*1440 for t,_,_ in reader]
    shape=[[float(t/(2*(h+p)))**j for j in range(k+1)] for t in dates]
    off=[i for i,t in enumerate(dates) if h<abs(t)<=h+p]
    on=[i for i,t in enumerate(dates) if abs(t)<=h]
    near=[i for i,t in enumerate(dates) if abs(t)<=5]
    vals=[]
    for col in (1,2):
        fit=coefficients([shape[i] for i in off],[reader[i][col] for i in off])
        def excess(i):
            return reader[i][col]/sum(a*b for a,b in zip(fit,shape[i]))-1
        def integrate(idx):
            return sum((dates[b]-dates[a])*(excess(a)+excess(b))/2 for a,b in zip(idx,idx[1:]))
        vals.append((integrate(on),integrate(near)))
    return vals
data={55:(943.077,37.8,40.6,3.41,8.19),65:(943.125,117.13,65.14,3.86,8.73),80:(943.374,49.3,10.5,9.46,9.55)}
with ZipFile(sys.argv[1]) as z:
    for i,(t0,eb,er,db,dr) in data.items():
        f=io.StringIO(z.read(f"rev6csv/F162F250STORM{i:03}rev6.csv").decode())
        rd=csv.reader(f);next(rd);source=[tuple(map(float,row)) for row in rd]
        acc=[];pk=[]
        for h,p,k in product((25,35,45,55,65),(45,55,70),(0,1,2)):
            (b,bp),(r,rp)=run(source,t0,h,p,k)
            if b>0 and r>0:
                acc.append(r/b)
            pk.append(rp/bp)
        mark=(len(acc),sum(r>1 for r in acc),sum(r*(er/dr)/(eb/db)>1 for r in acc))
        assert mark=={55:(45,45,39),65:(45,45,0),80:(44,2,0)}[i]
        print(i,mark,'integrated extrema',min(acc),max(acc),'central extrema',min(pk),max(pk))
