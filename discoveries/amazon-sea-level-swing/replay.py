#!/usr/bin/env python3
"""Replay source revisions available as of 2026-12-05. Python 3.10+, no third-party packages."""
import argparse
from collections import defaultdict
from csv import DictReader
from hashlib import sha256
import json
from math import atan2, cos, floor, radians, sin
from pathlib import Path
from statistics import mean
from urllib.request import Request, urlopen
from zipfile import ZipFile

DATA = {
    "basins.json": "https://gravis.gfz.de/basins/rivbas/river_basins.geojson",
    "baseCOST.zip": "https://gravis.gfz.de/zipcsvdata/TWS/COSTG/rivbas/Amazonas",
    "baseGFZ.zip": "https://gravis.gfz.de/zipcsvdata/TWS/GFZOP/rivbas/Amazonas",
    "aviso_raw.txt": "https://data.aviso.altimetry.fr/aviso-gateway/data/indicators/msl/MSL_Serie_MERGED_Global_AVISO_GIA_Adjust_Filter2m.txt",
    "nasa_mirror.txt": "https://earthindicators.org/data/NASA_SSH_GMSL_INDICATOR.txt",
}
R, OCEAN = 6371.0088, 361_000_000

def spherical_areas(feature):
    geom = feature["geometry"]
    polygons = geom["coordinates"] if geom["type"] == "MultiPolygon" else [geom["coordinates"]]
    estimates = [0., 0.]
    def vec(lon, lat):
        return cos(lat)*cos(lon), cos(lat)*sin(lon), sin(lat)
    def dot(a,b):
        return sum(x*y for x,y in zip(a,b))
    def cross(a,b):
        return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
    for polygon in polygons:
        for k,ring in enumerate(polygon):
            pts = [tuple(map(radians,p[:2])) for p in ring]
            swept = abs(sum((x2-x1)*(sin(y1)+sin(y2))/2 for (x1,y1),(x2,y2) in zip(pts,pts[1:])))
            v = [vec(*p) for p in pts]
            a = v[0]
            fan = abs(sum(2*atan2(dot(a,cross(b,c)),1+dot(a,b)+dot(b,c)+dot(c,a)) for b,c in zip(v[1:],v[2:])))
            for j,u in enumerate((swept,fan)):
                estimates[j] += (1 if k==0 else -1)*u*R*R
    return estimates

def basin_records(path, variable):
    with ZipFile(path) as z:
        (name,) = (name for name in z.namelist() if f"_{variable}_rivbas_Amazonas_" in name)
        fields = list(DictReader(z.read(name).decode("utf-8-sig").splitlines()))
    out = {}
    for r in fields:
        date = r["time [yyyy-mm-dd]"]
        y,m = map(int,date[:7].split("-"))
        out[y,m] = float(r["Amazonas [cm]"]), float(r.get("uncertainty_Amazonas [cm]",0.))
    return out

def altimetry(path, scale):
    buckets = defaultdict(list)
    for line in path.read_text().splitlines():
        if not line or line.startswith(("#","HDR")): continue
        t,v = map(float,line.split()[:2])
        y = floor(t)
        m = min(12,1+floor((t-y)*12))
        buckets[y,m].append(v*scale)
    return {k:mean(v) for k,v in buckets.items()}

def main():
    argv = argparse.ArgumentParser()
    argv.add_argument("--directory",type=Path,default=Path("input"))
    argv.add_argument("--download",action="store_true")
    args = argv.parse_args()
    paths = {n:args.directory/n for n in DATA}
    if args.download:
        args.directory.mkdir(parents=True,exist_ok=True)
        for name,url in DATA.items():
            req=Request(url,headers={"User-Agent":"Research1 reproducibility audit"})
            with urlopen(req,timeout=25) as src:
                paths[name].write_bytes(src.read())
    for name,path in paths.items():
        if name.endswith(".zip"):
            with ZipFile(path) as z:
                for inner in sorted(i for i in z.namelist() if "_tws_rivbas_" in i or "_leakage_rivbas_" in i):
                    print("input",inner,sha256(z.read(inner)).hexdigest())
        else:
            print("input",name,sha256(path.read_bytes()).hexdigest())
    geometry=next(f for f in json.loads(paths["basins.json"].read_text())["features"] if f["properties"]["name"]=="Amazonas")
    area,tri=spherical_areas(geometry)
    assert abs(area-tri)/area<0.0001
    print("Area km²", round(area,3),round(tri,3))
    factor=10*area/OCEAN
    for label,f in [("COST-G","baseCOST.zip"),("GFZ","baseGFZ.zip")]:
        raw=basin_records(paths[f],"tws")
        leak=basin_records(paths[f],"leakage")
        for tag,d in (("raw",raw),("less leakage",{k:(v-leak[k][0],s) for k,(v,s) in raw.items() if k in leak})):
            annual=[mean(d[y,m][0] for m in range(1,13)) for y in (2023,2024,2025)]
            climo=mean(mean(v for (y,k),(v,s) in d.items() if k==m and 2003<=y<=2022) for m in range(1,13))
            a,b,c=annual
            weights=mean(sum(d[y,m][1]*w for y,w in ((2023,1),(2024,2),(2025,1))) for m in range(1,13))
            print(label,tag,"annual cm",*(round(x,3) for x in annual),"baseline cm",round(climo,3),
                  "sea level terms 2024, 2025 and slowdown, mm",*(round(x,3) for x in (-factor*(b-a),-factor*(c-b),factor*(c-2*b+a))),"raw formal sigma upper",round(factor*weights,3))
            for ms in (range(1,7),[7],[7,8]):
                if all((2026,m) in d for m in ms):
                    print("2026 minus 2025 months",list(ms),"sea level term mm",round(-factor*mean(d[2026,m][0]-d[2025,m][0] for m in ms),3))
    for label,f,s in (("AVISO","aviso_raw.txt",1000),("NASA","nasa_mirror.txt",10)):
        d=altimetry(paths[f],s)
        vals=[mean(d[y,m] for m in range(1,13)) for y in (2023,2024,2025)]
        a,b,c=vals
        print(label,"global 2024, 2025 and slowdown, mm",*(round(x,3) for x in (b-a,c-b,2*b-a-c)))
        for ms in (range(1,7),[7],[7,8]):
            print(label,"2026 minus 2025 months",list(ms),round(mean(d[2026,m]-d[2025,m] for m in ms),3))

if __name__=="__main__":
    main()
