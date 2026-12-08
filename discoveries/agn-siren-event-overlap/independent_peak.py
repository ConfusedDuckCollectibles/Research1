"""Independently read the fixed FITS BINTABLE records and verify sky peaks."""
from math import log,pi,fsum
import struct,sys
from pathlib import Path

def header(f,offset):
    d={}
    pos=offset
    while True:
        row=f[pos:pos+80].decode('ascii')
        pos+=80
        if row.startswith('END '):
            return d,2880*((pos+2879)//2880)
        if row[8:10]=='= ':
            d[row[:8].strip()]=row[10:].split(' / ')[0].strip().strip("'").strip()

for name in sys.argv[1:]:
    f=Path(name).read_bytes()
    first,offset=header(f,0)
    assert first['NAXIS']=='0'
    meta,offset=header(f,offset)
    assert [meta[k] for k in ('NAXIS1','TTYPE1','TFORM1','TTYPE2','TFORM2')]==['40','UNIQ','K','PROBDENSITY','D']
    masses=[]
    peak=0.
    for j in range(int(meta['NAXIS2'])):
        uniq,den=struct.unpack_from('>qd',f,offset+40*j)
        order=(uniq.bit_length()-3)//2
        area=pi/(3*4**order)
        masses.append(den*area)
        peak=max(peak,den)
    assert abs(fsum(masses)-1)<2e-5
    print(name, 'all-sky maximum lnB:',log(4*pi*peak))
