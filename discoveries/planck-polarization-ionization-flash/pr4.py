import json
import numpy as np
import os,sys
from planck_2020_lollipop import lowlE
likes={name:lowlE({"lmin":lo,"lmax":hi},packages_path=os.getcwd()) for name,lo,hi in [("full",2,30),("large",2,6),("middle",7,18),("exclude_large",7,30)]}
for fname in sys.argv[1:]:
 for line in open(fname):
    row=json.loads(line)
    if 'dl' not in row: continue
    dl=np.array(row['dl'])
    ls=np.arange(len(dl))
    cl=np.zeros_like(dl)
    cl[2:]=dl[2:]*2*np.pi/(ls[2:]*(ls[2:]+1))
    row['pr4']={name:float(-2*like.loglike({'ee':cl},A_planck=1.)) for name,like in likes.items()}
    print(json.dumps(row))
