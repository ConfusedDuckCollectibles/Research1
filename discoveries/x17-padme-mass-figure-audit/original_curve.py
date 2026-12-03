"""Read solid and dashed paths of the official arXiv source figure."""
import fitz
import numpy as np
import hashlib
from pathlib import Path
fn=Path('paper/chi2_corr_nocorr2.pdf')
assert hashlib.sha256(fn.read_bytes()).hexdigest()=='9e6124e3c240592c7c36792510a4b3328a7c330ebcd198515e7e237125ee69ea'
p=fitz.open(fn)[0]
ps=p.get_drawings()
assert len(ps)==52
old=Path('old/chi2_corr.pdf')
assert hashlib.sha256(old.read_bytes()).hexdigest()=='09c9c0c826421710bc3fd84e5a156197a790531a165e2eaf6dc7ec158cfb8d8c'
po=fitz.open(old)[0]
oldps=po.get_drawings()
def vals(draws, i, m):
 d=draws[i]
 assert all(k[0]=='l' for k in d['items'])
 pts=[d['items'][0][1]]+[k[2] for k in d['items']]
 x, y=np.array([tuple(a) for a in pts]).T
 return np.interp(87.32997894+770.7647515*(m-16.2), x, (505.25860596-y)/48.76809692)
m=np.arange(16.735,17.035001,.005)
assert np.max(np.abs(vals(oldps,26,m)-vals(ps,40,m))) < 0.000003
for n,ds,a,b,target in [
 ('v1 solid',oldps,26,34,np.hypot(.02,.05)),
 ('v2 solid',ps,40,48,np.sqrt(.02**2+.05**2+.025**2)),
 ('v2 dashed',ps,2,3,np.sqrt(.02**2+.05**2+.025**2)),
]:
 v=vals(ds,b,m)-vals(ds,a,m)
 q=np.polyfit(m-16.9,v,2)
 e=v-np.polyval(q,m-16.9)
 s=1/np.sqrt(q[0])
 print(n,'center',16.9-q[1]/2/q[0],'PADME sigma',s,'inferred extra',np.sqrt(max(0,s*s-.02**2-.05**2)),'RMS',np.std(e))
 assert abs(s-target)<.00006
 assert np.std(e)<.004
 M=np.arange(16.75,17.025,.0001)
 xx=vals(ds,b,M); ii=np.argmin(xx); sl=M[xx-xx[ii]<=1]
 print(n,'combined figure minimum',M[ii],'+1 region',sl[0],sl[-1])
