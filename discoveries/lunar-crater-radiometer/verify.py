#!/usr/bin/env python3
"""Radiometer audit of LCRT report Table 2.1, Eq. 2.2 and Fig. 2.14."""
import argparse
from hashlib import sha256
from math import sqrt, log
from pathlib import Path
import struct

p=argparse.ArgumentParser()
p.add_argument("--fits", type=Path, help="optional original 2014 Haslam main FITS")
a=p.parse_args()
cold=10.983410835266113
if a.fits:
    data=a.fits.read_bytes()
    assert sha256(data).hexdigest()=="a1d36df6305fa39fd461de462990bdc19b1e9bbbe438125b0eef5956b07c8e3e"
    def header(off):
        fields={}
        for j in range(off,len(data),80):
            key=data[j:j+8].strip().decode()
            if key=="END":
                return fields,off+((j+80-off+2879)//2880)*2880
            if data[j+8:j+10]==b"= ":
                fields[key]=data[j+10:j+80].split(b"/",1)[0].strip().decode().strip("' ")
        raise ValueError("unclosed FITS header")
    primary, offset=header(0)
    assert int(primary["NAXIS"])==0
    t,offset=header(offset)
    assert (t["XTENSION"],t["TTYPE1"],t["TFORM1"])==("BINTABLE","TEMPERATURE","1024E")
    n=int(t["NAXIS1"])*int(t["NAXIS2"])//4
    assert n==12*512**2
    val,k=min((v[0],k) for k,v in enumerate(struct.iter_unpack(">f",data[offset:offset+4*n])))
    assert abs(val-cold)<1e-9 and k==2777847
    print(f"Haslam min {val:.8f} K, ring pixel {k}, {n:,} pixels")
Y=365.25*86400
B=1e6
R=.015
T=1e5
limit=R*sqrt(B*Y/2)
cut=408*(cold/limit)**.4
def mk(fre,idx=-2.5):return 1000*cold*(fre/408)**idx/sqrt(B*Y/2)
print("100,000 K per-channel mK, calendar year and half year:",
      1000*T/sqrt(B*Y),1000*T/sqrt(B*Y/2))
print("required days and half-year bandwidth (MHz):",(T/R)**2/B/86400,(T/R)**2/(Y/2)/1e6)
print("half-year system temperature limit (K), lower pointwise crossing MHz:",limit,cut)
for nu in (4.7,10,13,16.1,47):
    print(f"MHz {nu}: optimistic foreground floor, 1-MHz equivalent {mk(nu):.6f} mK")
for beta in (-2.5,-2.3,-2.1):
    print(f"Crossing for spectral index {beta}: {408*(cold/limit)**(-1/beta):.6f} MHz")
# A 1 MHz channel entirely below cut fails even with frequency-optimal weighting.
assert mk(12.5+.5)>15
# Independent rate formulation: channel Nyquist samples have two degrees
# per second per Hz, and squared Gaussian power has relative variance 2.
assert abs(1000*T*sqrt(2/(2*B*(Y/2)))-25.174625246080207)<1e-10
assert limit<T and (T/R)**2/B>Y
