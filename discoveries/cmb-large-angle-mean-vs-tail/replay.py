"""Replay against two versioned public Planck PR3 numerical products."""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import numpy as np
from tails import gram

p=argparse.ArgumentParser()
p.add_argument("--cache",type=Path,default=Path("planck-cache"))
p.add_argument("--fast",action="store_true",help="Use 100,000 draws per check instead of 1,000,000.")
a=p.parse_args()
a.cache.mkdir(exist_ok=True,parents=True)
pairs=[
    ("COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt",
     "50eecd4422e22026070bdacf9fa8a7e7ef3badf4fa50fffea040df669715cf51"),
    ("COM_PowerSpect_CMB-TT-full_R3.01.txt",
     "ccf3113604020536f6f13ccf51680a7316ad0f32da558eee7f625e613bdd5522"),
]
base="https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/"
paths=[]
for name,expected in pairs:
    f=a.cache/name
    if not f.exists():
        raw=subprocess.check_output(["curl","-fLsS","--max-time","60",base+name])
        if hashlib.sha256(raw).hexdigest()!=expected:
            raise ValueError(f"The public source changed: {name}")
        f.write_bytes(raw)
    if hashlib.sha256(f.read_bytes()).hexdigest()!=expected:
        raise ValueError(f"Cached input hash mismatch: {name}")
    paths.append(f)
ell=np.arange(2,101)
q=np.loadtxt(paths[1])[:len(ell)]
assert np.array_equal(q[:,0],ell)
G=gram(ell)
S=q[:,1]@G@q[:,1]
assert 6775<S<6779
print(f"Planck PR3 QML TT: full-sky-statistic value {S:.3f} uK^4 from tabulated power.",flush=True)
folder=Path(__file__).resolve().parent
env=os.environ.copy()
env["OPENBLAS_NUM_THREADS"]="2"
for script,opts in [
    ("tails.py",[]),
    ("tails.py",["--seed","205291"]),
    ("tails.py",["--maxell","20","--threshold","1336"]),
    ("broad.py",[]),
]:
    subprocess.run([sys.executable,"-B",str(folder/script),str(paths[0]),"--draws",
                    "100000" if a.fast else "1000000",*opts],env=env,check=True)
