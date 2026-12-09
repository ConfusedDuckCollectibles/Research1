"""Read the exact positional matches and independent older-catalog colors."""
import csv
from pathlib import Path
from importlib.util import spec_from_file_location,module_from_spec
m=spec_from_file_location('f','read-table.py'); t=module_from_spec(m);m.loader.exec_module(t)
import numpy as np
p=t.memfits('uds-catalog.fits'); e=t.memfits('uds-eazy.fits')
r=p[np.argmin((p['ra']-34.508456)**2+(p['dec']+5.199438)**2)]
assert r['id']==1080923
a=e[e['id']==r['id']]
assert len(a)==1 and a['ra'][0]==r['ra'] and a['dec'][0]==r['dec'] and a['z_spec'][0]<0
print('MINERVA DR0 UDS ID',r['id'],'EAZY redshift',float(a['z_phot'][0]),
      'F277W/F200W',float(r['f_f277w']/r['f_f200w']))
for field in ['uds','cosmos']:
    def nearest(name):
        v=Path(name).read_text().splitlines()
        idx=[i for i,l in enumerate(v) if l.startswith('_r\t')][0]
        d=[q for q in csv.DictReader([v[idx]]+[l for l in v[idx+3:] if l],delimiter='\t')]
        d.sort(key=lambda q:float(q['_r']))
        return d[0]
    z=nearest(field+'-redshift.tsv')
    row=nearest('primer-'+field+'.tsv')
    assert float(z['_r'])<.08 and row['ID'].strip()==z['ID'].strip() and not z['zspec'].strip()
    print('ASTRODEEP',field,'ID',z['ID'].strip(),'offset',float(z['_r']),'zphot',float(z['zphot']),
          'F277W/F200W',float(row['FF277W'])/float(row['FF200W']))
