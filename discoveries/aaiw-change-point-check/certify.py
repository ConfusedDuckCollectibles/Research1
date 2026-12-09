"""Run: python certify.py original-public-supplement.pdf (requires numpy, Pillow and Poppler)."""
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run
from hashlib import sha256
from datetime import date
from PIL import Image
import numpy as np
import argparse

EXPECTED='3108d4f3360340e843868608814c7c116b06ad6efea1351f1e1b6f04ed1f334e'
PLOT={
    "EN4": ((0,0,0), (548,565), date(2017,6,1)),
    "IAP": ((80,105,225), (583,610), date(2018,2,1)),
    "RG-ARGO": ((223,128,114), (503,528), date(2017,9,1)),
}
paper=Path(argparse.ArgumentParser().parse_known_args()[1][0]).resolve()
assert sha256(paper.read_bytes()).hexdigest()==EXPECTED
# End-of-record bound, deliberately padded: permit a 21-year record and
# three observations beyond the conservative late-2023 sampling date.
ceiling=3*(252-3)
assert ceiling==747
late_2023_x=1491
january2024_x=1498.5
assert (january2024_x-late_2023_x)/(1073.5/240)<2
with TemporaryDirectory() as tmp:
    for program, dim in [('pdftocairo',2400),('pdftoppm',3600)]:
        stem=Path(tmp)/program
        run([program,'-f','16','-l','16','-scale-to',str(dim),'-png',str(paper),str(stem)],check=True)
        path=next(stem.parent.glob(program+'-*.png'))
        a=np.array(Image.open(path).convert('RGB'),dtype='float64')
        m=dim/2400
        # Labels in the public middle panel are 4000, 2000, 0, ...,-8000.
        fit=np.polyfit(np.array([501,534,567,600.5,633.5,667,700])*m,
                       [4000,2000,0,-2000,-4000,-6000,-8000],1)
        print(program,'late-2023 upper bound under the figure caption',ceiling)
        for name,(rgb,(lo,hi),__) in PLOT.items():
            x=round(late_2023_x*m)
            y0=round(lo*m); y1=round(hi*m)
            d=((a[y0:y1,x-1:x+2]-np.array(rgb))**2).sum(2)
            iy,ix=np.unravel_index(d.argmin(),d.shape)
            u=float(np.polyval(fit,y0+iy))
            print(name,round(u),'RGB',a[y0+iy,x+ix-1].astype(int).tolist())
            if name!='EN4':
                assert abs(u)>ceiling+300
            if name=='RG-ARGO':
                assert u>2800
                # Even 2800 would require at least 12 additional months:
                assert max(k*(252-k) for k in range(12))<2800
dates=[v[2] for v in PLOT.values()]
span=(max(dates).year-min(dates).year)*12+max(dates).month-min(dates).month
assert span==8
print('date span in the plotted panel:',span,'months')
