"""Exact research replay via native Matplotlib PDF operators, independent of PyMuPDF."""
from pypdf import PdfReader
import numpy as np
from pathlib import Path
import sys,json
p=PdfReader(sys.argv[1] if len(sys.argv)>1 else "source/figures/sel_bf_all.pdf").pages[0]
ops=p.get_contents().operations
ext=p['/Resources']['/ExtGState']
dx=18.6
base=65.878125
yx0,yx100=50.976,82.656
slope=(yx100-yx0)/100
# Each of the three first-panel marker streams is a chain of translations.
series=[]
for i,(v,k) in enumerate(ops):
  if k!=b'cm' or len(v)!=6 or abs(float(v[4])-base)>1e-6: continue
  if ops[i+1][1]!=b'Do': continue
  yy=[float(v[5])]
  for j in range(1,9):
    w,l=ops[i+2*j]
    assert l==b'cm' and abs(float(w[4])-dx)<1e-5
    assert ops[i+2*j+1][1]==b'Do'
    yy.append(yy[-1]+float(w[5]))
  series.append((np.array(yy)-yx0)/slope)
assert len(series)==3
lo,hi,y=series
s=(hi-lo)/6
# Each observer is one stroked native PDF polyline with its alpha graphics state.
alpha=[]; profiles=[]
for i,(v,k) in enumerate(ops):
  if k!=b'S' or i<14: continue
  if ops[i-1][1]!=b'l' or abs(float(ops[i-1][0][0])-400.678125)>1e-5: continue
  j=i-1;pts={}
  while ops[j][1] in (b'l',b'm'):
    x,w=map(float,ops[j][0]);pts[round(x,4)]=w
    if ops[j][1]==b'm':break
    j-=1
  xs=[round(base+mo*dx,4) for mo in range(9)]
  if not all(x in pts for x in xs): continue
  for q in range(j-1,max(0,j-12),-1):
    if ops[q][1]==b'gs':
      opacity=float(ext[ops[q][0][0]]['/CA']);break
  else:raise RuntimeError(i)
  if opacity>=.9999: continue
  alpha.append(opacity);profiles.append([(pts[x]-yx0)/slope for x in xs])
p=np.asarray(profiles);a=np.asarray(alpha)
assert len(a)==1000,(len(a),p.shape)
chi=np.sum(((p-y)/s)**2,axis=1)
expected=10*1.4**(-chi/2)
assert np.max(abs(a-expected))<2e-7
idx=np.argsort(chi);w=np.exp(-(chi-chi.min())/2);w/=w.sum()
ess=1/(w@w)
result=dict(n=len(w), alpha_max_abs_error=float(abs(a-expected).max()),
            best_chi2=float(chi.min()), worst_chi2=float(chi.max()),ess=float(ess),
            top2_weight=float(w[idx[:2]].sum()), top3_weight=float(w[idx[:3]].sum()),
            top10_weight=float(w[idx[:10]].sum()),
            omitted_mass_upper_bound_untrimmed=float(99000*np.exp(-(chi.max()-chi.min())/2)*w.max()),
            top5=[dict(rank=i+1,chi2=float(chi[j]),weight=float(w[j]),v140=float(p[j,5])) for i,j in enumerate(idx[:5])],
            v140_obs=float(y[5]),sd140_obs=float(s[5]))
print(json.dumps(result,indent=2))
