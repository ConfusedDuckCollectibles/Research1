"""Independent Poppler/Pillow check of the published 12-month OS curve heights."""
import subprocess
from tempfile import TemporaryDirectory
from pathlib import Path
from PIL import Image
from statistics import median

with TemporaryDirectory() as d:
    p=Path(d)/'p'
    subprocess.run(['pdftoppm','-f','12','-l','12','-r','600','-png','eu.pdf',p],
                   check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
    im=Image.open(next(Path(d).glob('*.png'))).convert('RGB')
    s=600/72
    x=round((166.33486938476562+12*17.451012)*s)
    vals=[]
    for color in (0,191):
        yvals=[y+.5 for y in range(round(121*s),round(234*s))
               if im.getpixel((x,y))==(color,color,color)]
        assert yvals
        vals.append(100*(246.67138671875-median(yvals)/s)/(246.67138671875-110.56219482421875))
    print('Raster estimates percentage:',*vals,'gap',vals[0]-vals[1])
    assert abs(vals[0]-51.8461)<.22 and abs(vals[1]-27.4893)<.22
