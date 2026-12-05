#!/usr/bin/env python3
"""Fetch the public sources used by the optional figure check; no credentials."""
import hashlib, urllib.parse, urllib.request
from pathlib import Path
sources={
 'noaa_74318_DS1.pdf':(
    'https://repository.library.noaa.gov/view/noaa/74318/noaa_74318_DS1.pdf',
    '3aa7ce9d33d7a9169bbd79c013bfd6b5960e16dd46b8fd6a6c40a5f56c0c3b2e'),
 'bins_165km.mat':(
    'https://zenodo.org/records/19957898/files/bins_165km.mat?download=1',
    '8e9de28299ae3b89666ff2cbbfeab42d6490420a8e22aa55fbee60446248d3cf'),
 'bin16822_etopo1.nc':(
    'https://cwcgom.aoml.noaa.gov/erddap/griddap/etopo180.nc?altitude[(55.5):1:(57.0)][(-51.236):1:(-48.463)]',None),
 'bin16822_etopo2022.nc':(
    'https://oceanwatch.pifsc.noaa.gov/erddap/griddap/ETOPO_2022_v1_60s.nc?z[(55.5):1:(57.0)][(308.764):1:(311.537)]',None),
}
for name,(url,expected) in sources.items():
    p=Path(name)
    if not p.exists():
        with urllib.request.urlopen(urllib.parse.quote(url,safe=':/?=().-'),timeout=45) as src:
            p.write_bytes(src.read())
    actual=hashlib.sha256(p.read_bytes()).hexdigest()
    if expected and expected!=actual: raise ValueError(f'Unexpected source hash for {name}: {actual}')
    print(name,actual)
