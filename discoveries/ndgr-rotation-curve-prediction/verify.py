"""Verify the six SPARC incompatibility certificates with exact rational arithmetic."""
from fractions import Fraction as F
from pathlib import Path
from sys import argv
from zipfile import ZipFile
import hashlib
import json

def check(rows, certificate):
    n = len(rows)
    assert all(len(r) >= 6 and r[2] > 0 for r in rows)
    assert all(a[0] < b[0] for a, b in zip(rows, rows[1:]))
    coeff = [F(0)] * n
    for j, w in certificate["linear_terms"]:
        i, w = j-1, F(w)
        assert 0 <= i < n-2 and w >= 0
        t = (rows[i+1][0]-rows[i][0])/(rows[i+2][0]-rows[i][0])
        for d, f in enumerate((t-1, F(1), -t)):
            coeff[i+d] += w*f

    def square(v):
        return v*abs(v) if certificate["signed"] else v*v

    minimum = a = b = F(0)
    k = F(certificate["nsigma"])
    for g, (r, v, err, gas, disk, bulge, *_) in zip(coeff, rows):
        lo, hi = max(F(0), v-k*err), v+k*err
        minimum += g*((lo if g >= 0 else hi)**2-square(gas))
        a -= g*square(disk)
        b -= g*square(bulge)
    minimum += 10*min(a, 0)+10*min(b, 0)
    assert minimum == F(certificate["exact_margin"]) > 0
    return minimum

if __name__ == "__main__":
    source = Path(argv[1])
    assert hashlib.md5(source.read_bytes()).hexdigest() == "e4c8b92766026770ed35e5889064e12b"
    certificates = json.loads(Path(__file__).with_name("certificates.json").read_text())
    assert len(certificates) == 12
    with ZipFile(source) as z:
        for c in certificates:
            key, = [k for k in z.namelist() if k.endswith(c["galaxy"]+"_rotmod.dat")]
            rows = [tuple(map(F, row.split())) for row in
                    z.read(key).decode().splitlines()
                    if row.strip() and not row.lstrip().startswith("#")]
            margin = check(rows,c)
            print(c["galaxy"], "signed" if c["signed"] else "squared",
                  "certified positive contradiction margin", float(margin))
