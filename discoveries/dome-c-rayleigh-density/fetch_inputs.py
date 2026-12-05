"""Fetch the frozen public publisher and station inputs. No credentials."""
from hashlib import sha256
from pathlib import Path
import json
from urllib.request import Request, urlopen
manifest=json.loads(Path('source_manifest.json').read_text())
for file, data in manifest.items():
    path=Path(file)
    payload=path.read_bytes() if path.exists() else urlopen(Request(data['url'],headers={'User-Agent':'Research1-domec-replay/1.0'}),timeout=30).read()
    if sha256(payload).hexdigest()!=data['sha256']:
        raise ValueError(f'Input hash changed: {file}')
    if not path.exists():
        path.parent.mkdir(parents=True,exist_ok=True)
        path.write_bytes(payload)
