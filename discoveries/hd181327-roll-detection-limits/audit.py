#!/usr/bin/env python3
"""Replay a vector-plot sensitivity and sky-geometry comparison."""
import csv,datetime,json,math
from pathlib import Path
P=Path(__file__).parent
f=json.loads((P/'figure4.json').read_text())
d=json.loads((P/'mast_record.json').read_text())
g=next(csv.DictReader((P/'gaia_dr3.csv').open()))
assert g['source_id']=='6643589352010758400'
dist=1000/float(g['parallax'])
pm=math.hypot(float(g['pmra']),float(g['pmdec']))/1000
pix=.11
fwhm=.36
x0,x5=f['x0'],f['x5']
ticks=f['left_y_log10_ticks']
ys=(ticks[0]-ticks[-1])/3
def value(y):return 10**((ticks[0]-y)/ys)
def interp(r,path):
 x=x0+(x5-x0)*r/5
 for (u,v),(w,z) in zip(path,path[1:]):
  if u<=x<=w and w>u:return value(v+(x-u)*(z-v)/(w-u))
 raise ValueError(r)
best,worst=(f[x] for x in ('best_path_points','worst_path_points'))
date=lambda mjd:(datetime.datetime(1858,11,17,tzinfo=datetime.timezone.utc)+datetime.timedelta(days=mjd)).isoformat(timespec="seconds")
print("MAST association interval UTC:",date(d['t_min']),"to",date(d['t_max']))
assert date(d['t_min']).startswith('2023-09-04')
print(f"Gaia inverse-parallax distance: {dist:.4f} pc; proper motion norm {1000*pm:.4f} mas/yr")
r=math.hypot(.016,.506)
rr=json.loads((P/'rolls.json').read_text())
assert [i["OBSERVTN"] for i in rr]==["006","007"]
assert all(i["DATE-OBS"]=="2023-09-04" and i["FILTER"]=="F1140C" for i in rr)
roll=rr[1]["ROLL_REF"]-rr[0]["ROLL_REF"]
print("MIRI target exposure UTC:",*[i["DATE-OBS"]+" "+i["TIME-OBS"] for i in rr])
print(f"FITS PA_V3 difference {rr[1]['PA_V3']-rr[0]['PA_V3']:.6f} deg; ROLL_REF difference {roll:.6f} deg")
sep=2*r*math.sin(math.radians(roll)/2)
theta=math.degrees(2*math.asin(fwhm/(2*r)))
print(f"S1 separation {r:.6f} arcsec; geometric roll chord {sep:.6f} arcsec = {sep/pix:.3f} pixels, {sep/fwhm:.3f} nominal FWHM")
print(f"Geometric roll for one nominal FWHM at this separation: {theta:.3f} degrees")
print(f"Star moves {3*pm:.4f} arcsec in 3 years ignoring parallax; max annual parallax difference {2*float(g['parallax'])/1000:.4f} arcsec")
pa=math.radians(99);inc=math.radians(30)
major=.016*math.sin(pa)-.506*math.cos(pa)
minor=.016*math.cos(pa)+.506*math.sin(pa)
print(f"S1 sky-projected radius {r*dist:.3f} au; in the adopted coplanar disk geometry {math.hypot(major,minor/math.cos(inc))*dist:.3f} au")
print("Model-curve horizontal levels from plot (uJy):",", ".join(f"{value(y):.3f}" for y in f['mass_marker_y']))
for rr in (r,62.5/dist,1.30):
 print(f"At {rr:.6f} arcsec: best {interp(rr,best):.3f} uJy; worst {interp(rr,worst):.3f} uJy")
rlo=61*math.cos(inc)/dist
rhi=64/dist
grid=sorted([rlo,rhi]+[5*(x-x0)/(x5-x0) for x,y in best+worst if rlo<5*(x-x0)/(x5-x0)<rhi])
a=[interp(q,best) for q in grid];b=[interp(q,worst) for q in grid]
print(f"Coplanar 61–64 au range {rlo:.6f}–{rhi:.6f} arcsec: best {min(a):.3f}–{max(a):.3f} uJy, worst {min(b):.3f}–{max(b):.3f} uJy")
assert max(a)<16<26<min(b) and min(b)<41<max(b)<69
