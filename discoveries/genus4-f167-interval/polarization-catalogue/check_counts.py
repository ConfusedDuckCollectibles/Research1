"""Check both enumeration histograms and exact mass sums."""
from ast import literal_eval
from collections import Counter
from fractions import Fraction
from pathlib import Path
import re
def read_secondary():
    return {int(i): tuple(literal_eval(z)) for i,n,z in re.findall(r'^alt (\d+) (\d+) (\[.*?\])$',Path('seed.log').read_text(),re.M)}
primary={}
for path in ['scan-genus1.log','scan-genus2.log']:
    for i,v in re.findall(r'^ORDERS (\d+) (\[.*?\])$',Path(path).read_text(),re.M):
        primary[int(i)]=tuple(literal_eval(v))
expect={1:{2:14,4:20,8:4},2:{2:12,4:20,20:4}}
secondary=read_secondary()
assert primary.keys()==secondary.keys()==expect.keys()
for i,groups in sorted(expect.items()):
    assert Counter(primary[i])==Counter(secondary[i])==groups
    mass=sum(Fraction(n,k) for k,n in groups.items())
    assert mass=={1:Fraction(25,2),2:Fraction(56,5)}[i]
    print('genus',i,'classes',sum(groups.values()),'automorphism histogram',groups,'mass',mass)
print('Remaining classes with order two:',sum(h[2] for h in expect.values()))
