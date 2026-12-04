"""Create the included Earth parallax factors from the public Horizons vectors."""
import json,sys
from datetime import datetime,timezone
import numpy as np
from scipy.interpolate import CubicSpline
RA_DEC=(281.488209538151,16.96680868263056)  # Gaia DR4 source 4511290951726598656, ICRS
def jd(y):
    iy=int(y); a=datetime(iy,1,1,tzinfo=timezone.utc); b=datetime(iy+1,1,1,tzinfo=timezone.utc)
    return (a.timestamp()+(b-a).total_seconds()*(y-iy))/86400+2440587.5
ra,dec=np.deg2rad(RA_DEC)
EN=np.array([[-np.sin(ra),-np.cos(ra)*np.sin(dec)],[np.cos(ra),-np.sin(ra)*np.sin(dec)],[0.,np.cos(dec)]])
s=json.load(open(sys.argv[1]))['result'].split('$$SOE')[1].split('$$EOE')[0]
a=np.array([[float(x) for x in [f[0],*f[2:5]]] for f in (l.split(',') for l in s.strip().splitlines())])
ep=CubicSpline(a[:,0],a[:,1:])
def tab(path):
    t=np.loadtxt(path,delimiter=',',skiprows=1)[:,0]
    return -ep([jd(v) for v in t])@EN
np.savetxt('earth-parallax.csv',np.column_stack((tab('astvector.csv'),tab('photvector.csv'))),delimiter=',',
           fmt='%.12f',header='astro_east,astro_north,photo_east,photo_north',comments='')
