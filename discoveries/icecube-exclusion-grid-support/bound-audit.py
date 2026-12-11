"""Check computational support for the neutrino exclusion archive. Standard library."""
import argparse,json
from decimal import Decimal as D
from collections import Counter,defaultdict
from pathlib import Path
from bisect import bisect_left
p=argparse.ArgumentParser();p.add_argument('data',type=Path);p.add_argument('--write',type=Path);a=p.parse_args()
root=a.data
J=lambda f:json.loads(f.read_text(),parse_float=D,parse_int=D)
lim=J(root/'limits.json')['limits_95cl']
bounds=J(root/'scalar_field_boundaries.json')
def decimal(v):return v if isinstance(v,D) else D(str(v))
def nearest(xs,x):
 j=min(range(len(xs)),key=lambda i:abs(xs[i]-x))
 assert abs(xs[j]-x)<D('0.00006'),(xs[j],x)
 return j
def finite_support(xs,ys):
 out=[]
 for i,y in enumerate(ys):
  if y is not None:
   if i==0 or ys[i-1] is None:out.append([xs[i],xs[i]])
   else:out[-1][1]=xs[i]
 return out
def overlap(a,b,c,d):return max(a,c),min(b,d)
def length(it):return sum((max(D(0),b-a) for a,b in it),D(0))
def clamp(spans,lo,hi):
 return [z for a,b in spans if (z:=overlap(a,b,lo,hi))[0]<=z[1]]
tol=D('.000061') # published mass/interval JSON is rounded to six significant digits
X=defaultdict(Counter); extrema=[]; out=[]; matched=0
for model,db in sorted(lim.items()):
 for data,re in sorted(db.items()):
  for comp,mm in sorted(re.items()):
   bins={}
   for row in mm['masses']:
    pl=row['plane']; m=row['log10_mass_eV']
    if pl not in bins:
     f=root/'chi2'/f'{model}__{pl}__{data}__{comp}.json';bins[pl]=J(f)
    grid=bins[pl]
    i=nearest(grid['log10_mass_eV'],m)
    x=grid['log10_mass_eV'][i]
    vals=grid['chi2'][i];cx=grid['log10_coupling']
    runs=finite_support(cx,vals)
    q=X[data,comp];q['rows']+=1
    if not runs:
     q['rows_no_finite_grid']+=1
     if row['excluded_log10_coupling']:q['exclusions_despite_empty']+=1
     continue
    matched+=1
    fp=runs[0][0];lp=runs[-1][1]
    if len(runs)>1:q['fragmented_grid_rows']+=1
    ext=row['highest_coupling_computed']-lp
    if ext>tol:
     q['top_metadata_above_evaluated']+=1;extrema.append((ext,'metadata',model,data,comp,x,lp,row['highest_coupling_computed']))
    if fp-row['lowest_coupling_computed']>tol:q['bottom_metadata_below_evaluated']+=1
    cap=lp
    W=[decimal(v['slope'])*x+decimal(v['intercept']) for v in mm['not_modelled'].values()]
    if model in bounds and x<=bounds['log10_mass_eV'][-1] and x>=bounds['log10_mass_eV'][0]:
     k=nearest(bounds['log10_mass_eV'],x)
     if bounds[model][k] is not None:W.append(bounds[model][k])
    phys=min(W,default=D('Infinity'))
    cap=min(cap,phys)
    q['domain_cap_below_highest']+=int(phys<lp-tol)
    full=[list(map(decimal,h)) for h in row['excluded_log10_coupling']]
    if full:q['nonempty_exclusion']+=1
    if not full:continue
    aft=max(b for l,b in full)-lp
    afp=max(b for l,b in full)-phys
    if aft>tol:
     q['interval_above_evaluated']+=1;extrema.append((aft,'exclusion',model,data,comp,x,lp,max(b for l,b in full)))
    if afp>tol:q['interval_over_notmodelled_line']+=1
    clipped=[z for l,h in runs for z in clamp(full,l,min(h,cap)) if z[1]>z[0]]
    if length(full)-length(clipped)>tol:q['exclusion_shrank']+=1
    if length(full)>tol and not clipped:q['exclusion_removed']+=1
    if a.write:
     out.append({'model':model,'dataset':data,'composition':comp,'log10_mass_eV':float(x),'max_evaluated_log10_coupling':float(lp),'domain_upper_bound':float(phys) if phys.is_finite() else None,
        'reported_exclusions':[[float(v) for v in r] for r in full],'grid_and_domain_clipped_exclusions':[[float(v) for v in r] for r in clipped]})
    if model=='le_lmu' and data.startswith('icecube') and comp=='fitted' and x==D(-30):
     assert lp==D('-28.5') and ext>D(26) and aft==D('26.5')
     print('representative',model,data,comp,x,'actual support',runs,'reported',full,'cutoff',phys,'clipped',clipped)
for k,v in sorted(X.items()):print(k,dict(sorted(v.items())))
print('match',matched)
for e in sorted(extrema,reverse=True)[:15]:print('top discrepancy',e)
if a.write:a.write.write_text(json.dumps(out,indent=1)+'\n')
