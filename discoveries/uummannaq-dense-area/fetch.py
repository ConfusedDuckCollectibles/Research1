#!/usr/bin/env python3
"""Retrieve and verify the 27 CTD profile objects used in the audit."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen

out=Path('casts')
out.mkdir(exist_ok=True)
base='https://arcticdata.io/metacat/d1/mn/v2/object/'

def get(line):
    name,pid,sha=line.split()
    dest=out/name
    if dest.exists() and sha256(dest.read_bytes()).hexdigest()==sha:
        return
    assert name==Path(name).name and pid.startswith('urn:uuid:')
    with urlopen(base+pid,timeout=45) as stream:
        data=stream.read()
    if sha256(data).hexdigest()!=sha:
        raise ValueError(f"Unexpected bytes for {name}")
    dest.write_bytes(data)

with ThreadPoolExecutor(max_workers=5) as ex:
    list(ex.map(get,Path('casts.tsv').read_text().splitlines()))
print('Confirmed all 27 downcast source files.')
