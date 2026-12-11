#!/usr/bin/env python3
"""Recover Fig. 8's published chunk uncertainties from its embedded raster."""
from PIL import Image
import numpy as np
import sys,csv

im=np.array(Image.open(sys.argv[1]).convert('RGB'))
assert im.shape==(1440,1440,3)
series=[
    ('pixel',(102,153,204),(235,344,453,562,671,780,889,998,1108,1217),(616,637,658,657,660,527,685,734,742,723)),
    ('model',(153,68,85),(258,367,476,586,695,804,913,1022,1131,1240),(738,735,743,748,739,670,759,795,810,833))]
w=csv.writer(sys.stdout,lineterminator='\n')
w.writerow(['method','wavelength_nm','width_top_panel_m_s','width_middle_panel_m_s'])
for name,rgb,centers,middle_y in series:
    for j,(x,mid_y) in enumerate(zip(centers,middle_y)):
        # Keep the exact series-colour pixels around the point.
        box=im[50:300,x-14:x+15,:]
        m=np.all(box==rgb,axis=-1)
        if name=="pixel":
            m|=np.all(box==(112,143,173),axis=-1) # overlap with dotted zero line
        cap_rows=np.flatnonzero(m.sum(axis=1)>=14)
        caps=np.split(cap_rows,np.flatnonzero(np.diff(cap_rows)>1)+1)
        assert len(caps)==2 and all(len(c)>1 for c in caps)
        y=[np.mean(c) for c in caps]
        # The first panel's 0/100 m/s ticks differ by 112 pixels.
        from_cap=(y[-1]-y[0])/2*100/112
        # Independent middle panel: sigma=10,20,30 y ticks are 134 pixels apart.
        # Recorded marker y centre approximations are ±1 pixel by inspection.
        from_marker=20+(694-mid_y)*10/134
        assert abs(from_cap-from_marker)<0.8
        w.writerow([name,f'{509+(j+.5)*9.4:.1f}',f'{from_cap:.3f}',f'{from_marker:.3f}'])
