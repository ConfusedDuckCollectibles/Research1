from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen

COMMIT = "bb0c1c9009dc76d1391300e169e8df38fd1096db"
BASE = f"https://raw.githubusercontent.com/CobayaSampler/bao_data/{COMMIT}/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb"
files = {
    "mean": "9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585",
    "cov": "252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509",
}

for kind, digest in files.items():
    path = Path(kind + ".txt")
    if path.exists() and sha256(path.read_bytes()).hexdigest() == digest:
        continue
    with urlopen(BASE + "_" + kind + ".txt", timeout=30) as f:
        data = f.read()
    assert sha256(data).hexdigest() == digest, (kind, "unexpected data")
    path.write_bytes(data)
