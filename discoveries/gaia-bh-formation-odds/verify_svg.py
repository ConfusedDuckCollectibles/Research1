"""Independent Cairo PDF interpretation to verify MuPDF's geometry."""
from xml.etree import ElementTree as E
from pathlib import Path
import re
import subprocess
import numpy as np
BLACK='rgb(0%, 0%, 0%)'
def elems(page):
 out=f'cairo-{page}.svg'
 subprocess.run(['pdftocairo','-f',str(page),'-l',str(page),'-svg','04307.pdf',out],check=True)
 return [a.attrib for a in E.parse(out).iter() if a.tag.endswith('path')]
def numbers(s):return list(map(float,re.findall(r'-?\d+(?:\.\d+)?',s)))
def axis(z):
 rr=[(numbers(a['d']),numbers(a['transform'])) for a in z if a.get('stroke')==BLACK and a.get('stroke-width')=='0.5' and a.get('transform') and len(numbers(a.get('d','')))==4]
 m,t=next((v,t) for v,t in rr if v[1]==v[3] and v[2]-v[0]>150)
 return m[0],m[2],t
F=elems(4);a,b,t=axis(F)
xa=t[0]*a+t[4];xb=t[0]*b+t[4]
shade=sorted([a for a in F if a.get('fill-opacity')=='0.3' and len(a.get('d',''))>10000],key=lambda d: min(numbers(d['d'])[::2]))
assert len(shade)==2
def limit(d):
 x=numbers(d['d'])[::2]
 return (np.array([min(x),max(x)])-xa)/(xb-xa)
f,q=map(limit,shade)
odds=lambda x:x/(1-x)
rho=odds(f)/odds(q)
A=elems(5);a,b,_=axis(A)
factors=sorted([numbers(d['d']) for d in A if d.get('fill')=='none' and d.get('stroke-width')=='1' and d.get('stroke') not in ('none',None,BLACK) and len(numbers(d.get('d','')))==4],key=lambda v:-v[1])
assert len(factors)==24 and all(ya==yb for x,ya,z,yb in factors)
source=np.array([list(map(float,l.split()[1:])) for l in Path('factors.tsv').read_text().splitlines()])
p0=(np.array([(v[0],v[2]) for v in factors])-a)/(b-a)
r=odds(p0)/odds(q)
print('Cairo conditional odds max difference',np.max(abs(p0-source[:,:2])))
print('Cairo recovered factor max log difference',np.max(abs(np.log(r/source[:,2:]))))
print('Cairo detection ratios',rho.tolist())
assert np.max(abs(p0-source[:,:2]))<.00005
assert np.max(abs(np.log(r/source[:,2:])))<.006
