"""Extract model-score and prospective-information ranges from experiment output."""
import argparse
from pathlib import Path
p=argparse.ArgumentParser()
p.add_argument('results',type=Path,nargs='?',default=Path('results-final.txt'))
a=p.parse_args()
runs=[]
for line in a.results.read_text().splitlines():
    f=line.split()
    if f[0]=='CONFIG':
        runs.append(dict(config=' '.join(f[1:])))
    elif f[0] in ('P','Q','R'):
        assert f[1]=='full' and f[3]=='heldout'
        runs[-1][f[0]]=list(map(float,[f[2],*f[4:7]]))
    elif f[0]=='BEST_FUTURE':
        runs[-1]['future'+f[1]]=(float(f[2]),float(f[3]),f[4],f[5])
assert runs and all('P'in x and 'Q'in x and 'R'in x for x in runs)
for rival in ('R','Q'):
    vals=[z['P'][0]-z[rival][0] for z in runs]
    s=[z['P'][j]-z[rival][j] for z in runs for j in range(1,4)]
    places=[z['future'+rival][0] for z in runs]
    nats=[z['future'+rival][1] for z in runs]
    print(rival,'log marginal likelihood differences',round(min(vals),4),round(max(vals),4),
          'heldout log-density differences',round(min(s),4),round(max(s),4),
          'best future years',places,'information range',min(nats),max(nats))
