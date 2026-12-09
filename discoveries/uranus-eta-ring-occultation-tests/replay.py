"""Download the pinned public ancillary table and run the analysis."""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import sys
from urllib.request import urlopen

parser=argparse.ArgumentParser()
parser.add_argument("--data",type=Path,default=Path("datafile5.txt"))
parser.add_argument("--fast",action="store_true",help="Run the chronology and one shorter resampling check.")
args=parser.parse_args()
url="https://arxiv.org/src/2612.10011v1/anc/datafile5.txt"
digest="0545b649309d944208e0e29d10512b3835d1e080d5d1fc1addb282d127a1eda6"
if not args.data.exists():
    with urlopen(url,timeout=40) as response:
        body=response.read()
    if hashlib.sha256(body).hexdigest()!=digest:
        raise ValueError("arXiv served a different ancillary table")
    args.data.write_bytes(body)
if hashlib.sha256(args.data.read_bytes()).hexdigest()!=digest:
    raise ValueError("Ancillary table SHA-256 mismatch")
print("arXiv v1 ancillary input hash matched.",flush=True)
here=Path(__file__).resolve().parent
env=os.environ.copy()
env["OPENBLAS_NUM_THREADS"]="2"
def run(script,*flags):
    subprocess.run([sys.executable,"-B",str(here/script),*flags,str(args.data.resolve())],env=env,check=True)
run("chronology.py")
cases=[
    ("All six rings, per observation",("--trials","3999")),
    ("All six rings, +/-1 degree/day",("--trials","1999","--half","1")),
    ("All six rings, per date weight",("--trials","1999","--weight")),
    ("Equal date weights, normalize by date count",("--trials","1999","--weight","--date-df")),
    ("All six rings, separate intercept by date",("--trials","3999","--within")),
    ("All six rings, finer speed grid",("--trials","1999","--step",".000125")),
]
if args.fast:cases=[("Quick check (199 draws)",("--trials","199"))]
for name,options in cases:
    print("\n"+name,flush=True)
    run("search.py",*options)
