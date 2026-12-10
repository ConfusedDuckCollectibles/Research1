"""Independent variance/contrast check using only the R-exported numeric array."""
import csv
import sys
from statistics import mean, variance
def corrected_quantile(x,p):
    y=sorted(x); t=(len(y)-1)*p; j=int(t)
    return y[j]+(y[j+1]-y[j])*(t-j)
def ci(x): return ' '.join(f'{corrected_quantile(x,p):.6f}' for p in (.025,.5,.975))
with open(sys.argv[1],newline='') as f:
    reader=csv.reader(f); next(reader); rows=[list(map(float,r)) for r in reader]
assert [r[0] for r in rows]==list(range(2000,2024))
y=[r[1] for r in rows]; draws=list(zip(*(r[3:] for r in rows)))
assert len(draws)==4000
r2=[]
for p in draws:
    v=variance(p); r2.append(v/(v+variance([a-b for a,b in zip(y,p)])))
print(f'R2 mean {mean(r2):.6f}; 2.5%, median, 97.5% {ci(r2)}')
assert abs(mean(r2)-0.4476548325702587)<1e-9
for k in (1,4,6,8):
    observed=mean(y[:k])-mean(y[-k:])
    fitted=[mean(p[:k])-mean(p[-k:]) for p in draws]
    print(f'window {k} observed {observed:.6f}; fitted {ci(fitted)}; ratio {ci([v/observed for v in fitted])}')
