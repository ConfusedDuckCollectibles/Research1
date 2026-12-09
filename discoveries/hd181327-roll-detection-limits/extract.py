"""Read vector curves from the original arXiv Figure 4 PDF."""
import json
import fitz
import sys
p=fitz.open(sys.argv[1])[0]
d=p.get_drawings()
near=lambda a,b:abs(a-b)<1e-3
longhor=[t for t in d if t['type']=='s' and len(t['items'])==1 and t['rect'].width>500 and t['rect'].height<.001]
edges=[t['rect'] for t in longhor if t['color']==(0.,0.,0.)]
assert len(edges)>=2
x0,x5=edges[0].x0,edges[0].x1
ticks=sorted({t['rect'].y0 for t in d if t['type']=='fs' and near(t['rect'].width,3.5)
    and t['rect'].height<.001 and near(t['rect'].x1,x0)},reverse=True)
assert len(ticks)==4
dy=(ticks[0]-ticks[-1])/3
assert all(near((ticks[0]-y)/dy,i) for i,y in enumerate(ticks))
paths=[t for t in d if t['type']=='s' and t['color']==(0.,0.,0.) and len(t['items'])>45 and t['rect'].width>500]
assert len(paths)==2
paths.sort(key=lambda t:t['dashes']!='[] 0')
assert paths[0]['dashes']=='[] 0' and paths[1]['dashes']!='[] 0'
take=lambda q: [[float(x.x),float(x.y)] for x in [q['items'][0][1]]+[a[2] for a in q['items']]]
z={"x0":x0,"x5":x5,"left_y_log10_ticks":ticks,"best_path_points":take(paths[0]),
   "worst_path_points":take(paths[1]),"mass_marker_y":[t['rect'].y0 for t in longhor if t['color'] not in ((0.,0.,0.),None)]}
assert len(z["mass_marker_y"])==4
print(json.dumps(z,indent=1))
