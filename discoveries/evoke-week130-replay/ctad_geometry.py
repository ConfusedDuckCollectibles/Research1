import json, math
import numpy as np
from itertools import product
from scipy.stats import t, norm, chi2
import fitz

page=fitz.open("ctad.pdf")[22]
paths=page.get_drawings()
pcoords={}; ptchecks={}
# indexes are based on printing the graphical objects; assert colors and time coordinates.
panels=[('evoke',[(928,927),(460,492),(256,262)],(21,39),((25,22),(44,42)),(243.67,271.89),16.2275/2.5),
        ('evoke+',[(976,977),(433,448),(233,231)],(72,91),((75,73),(96,94)),(580.87,608.69),18.44/2.5)]
def wtest(diff,s0,s1,n0,n1):
    a,b=s0*s0,s1*s1
    sd=math.sqrt(a+b)
    df=(a+b)**2/(a*a/(n0-1)+b*b/(n1-1))
    return 2*t.sf(abs(diff/sd),df),sd,df
allr={}
for name,counts,series,errpaths,weekxs,scale in panels:
    result={}
    for k,w in enumerate((130,156)):
        geom=[]
        ns=counts[k+1]
        for a,col in enumerate((0.,.78)):
            series_path=paths[series[a]]
            ep=paths[errpaths[a][k]]
            assert abs(series_path['color'][0]-col)<.001
            assert series_path['color']==ep['color']
            points={(pt.x,pt.y) for seg in series_path['items'] for pt in seg[1:]}
            x,y=min(points,key=lambda pp: abs(pp[0]-weekxs[k]))
            cent=(ep['rect'].y0+ep['rect'].y1)/2
            assert abs(y-cent)<.62 and abs(x-weekxs[k])<.7 and abs(ep['rect'].x0-weekxs[k])<.15
            base_y=paths[series[a]]['rect'].y0
            geom.append((-(cent-base_y)/scale,(ep['rect'].y1-ep['rect'].y0)/(2*scale),y,cent))
        d=geom[0][0]-geom[1][0]; p,se,df=wtest(d,geom[0][1],geom[1][1],*ns)
        pp=[wtest(d+dm,geom[0][1]+sm0,geom[1][1]+sm1,*ns)[0] for dm,sm0,sm1 in product([-.04,.04],[-.025,.025],[-.025,.025])]
        # All changes are treatment-minus-placebo, positive favors treatment.
        alt=(geom[1][2]-geom[0][2])/scale
        p_alt=wtest(alt,geom[0][1],geom[1][1],*ns)[0]
        result[str(w)]=dict(alt_difference=alt,alt_p=p_alt,n=ns,sem_change=geom[0][0],pl_change=geom[1][0],sem_se=geom[0][1],pl_se=geom[1][1],
             difference=d,contrast_se=se,df=df,two_sided_p=p,p_vec_tolerance=[min(pp),max(pp)])
    allr[name]=result
for w in ('130','156'):
   stats=[allr[z][w] for z in allr]
   a,b=stats
   dd=a['difference']-b['difference']; ss=math.hypot(a['contrast_se'],b['contrast_se'])
   se=(sum(1/x['contrast_se']**2 for x in stats))**-.5
   d=sum(x['difference']/x['contrast_se']**2 for x in stats)*se**2
   print('pooled descriptive contrast, not randomized full-sample estimate',w,d,se,'interaction p',2*norm.sf(abs(dd/ss)))
print(json.dumps(allr,indent=2))
json.dump(allr,open('ctad_geometry.json','w'),indent=2)
