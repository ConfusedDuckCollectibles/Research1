"""Extract plotted channel steps and radial points from the vector PDF."""
import fitz, json
from pathlib import Path
d=fitz.open(Path(__file__).with_name('article.pdf'))
RGB={'FAST':(.172549,.627451,.172549),'VLA':(.121569,.466667,.705882)}
ry={'FAST':(358.4922790527344,8.97792053222656),'VLA':(257.02874755859375,29.1102294921875)}
vx=lambda x:380+(x-67.20346069335938)*105/(287.7757263183594-67.20346069335938)
channels={}
for name,target in RGB.items():
    dv=[]
    for e in d[6].get_drawings():
        if e['color'] and max(abs(a-b) for a,b in zip(target,e['color']))<.000002 and len(e['items'])==63:
            for typ,p1,p2 in e['items']:
                if typ=='l' and abs(p1.y-p2.y)<.00001 and abs(p1.x-p2.x)>1:
                    a,b=sorted((vx(p1.x),vx(p2.x)))
                    y0,k=ry[name]
                    dv.append([a,b,(y0-p1.y)/k])
    assert len(dv)>=32
    channels[name]=sorted(dv)
print(json.dumps(channels))
