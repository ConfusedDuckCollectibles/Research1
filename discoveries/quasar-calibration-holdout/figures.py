"""Measure plotted posterior peaks from the authors' vector PDF and a Poppler render."""
from pathlib import Path
import subprocess
import io
import fitz
import numpy as np
from PIL import Image

axes=[((52,146),(10,106),'gamma'),((146,237),(107,200),'beta'),((329,421),(296,390),'alpha')]
def replay(file):
    d=fitz.open(file);p=d[0]
    txt=p.get_text('words')
    assert [w[4] for w in txt if w[0]>370 and w[1]<42]==['standard','-evo']
    shapes=p.get_drawings()
    img=np.array(Image.open(io.BytesIO(subprocess.check_output(['pdftoppm','-singlefile','-png','-scale-to','1600',str(file)]))).convert('RGB'))
    sx,sy=img.shape[1]/p.rect.width,img.shape[0]/p.rect.height
    arr=np.transpose(img.astype('int16'),(2,0,1))
    colors={'blue':arr[2]-arr[0]>40,'orange':arr[0]-arr[2]>40}
    peaks={}
    for (x0,x1),(y0,y1),name in axes:
        ticks=[]
        for x,y,xe,ye,word,*_ in txt:
            xm=(x+xe)/2
            if y>385 and y<390 and x0<xm<x1:
                try: ticks.append((xm,float(word)))
                except ValueError: pass
        assert len(ticks)>=2,(name,ticks)
        slope,a=np.polyfit(np.array(ticks)[:,0],np.array(ticks)[:,1],1)
        row={}
        for col,mask in colors.items():
            candidates=[]
            for s in shapes:
                c=s['color'];r=s['rect']
                if not c or s['type']!='s' or not (30<=len(s['items'])<=65 and y0<r.y0<y0+13 and y1-2<r.y1<y1+1):
                    continue
                if (c[2]>c[0] if col=='blue' else c[0]>c[2]) and abs(c[2]-c[0])>.25:
                    v=[pt for seg in s['items'] if seg[0]=='l' for pt in seg[1:]]
                    candidates.append(min(v,key=lambda pt:pt.y).x)
            assert len(candidates)==(0 if name=='alpha' and col=='orange' else 1),(name,col,candidates)
            if not candidates:continue
            l,h=int(x0*sx),int(x1*sx); v,w=int(y0*sy),int((y0+13)*sy)
            yy,xx=np.where(mask[v:w,l:h])
            top=yy.min()
            mid=(np.mean(xx[yy<=top+1])+l)/sx
            assert abs(mid-candidates[0])<.9
            row[col]=round(slope*candidates[0]+a,4)
        peaks[name]=row
    return peaks
if __name__=='__main__':
    import sys
    for fname in sys.argv[1:]:
        print(fname,replay(Path(fname)))
