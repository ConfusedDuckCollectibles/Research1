import hashlib
import os
from pathlib import Path
import subprocess
import sys

base="https://ars.els-cdn.com/content/image/1-s2.0-S1556086426027012-"
pinned={
 "mmc1.pdf":"b490778dd8243653b922116434df803ab96cf63e9b3c9202878a730c73243fb4",
 "gr2_lrg.jpg":"1b8b28fb4075f4a37aeac15d25190fdbbb4e9d7545c1d7b8e52c08611870aa33"
}
here=Path(__file__).resolve().parent
folder=Path(sys.argv[1] if len(sys.argv)>1 else "source-cache")
folder.mkdir(parents=True,exist_ok=True)
os.chdir(folder)
for n,digest in pinned.items():
    path=Path(n)
    if not path.exists():
        body=subprocess.check_output(["curl","--fail","--silent","--show-error","--location","--max-time","60",base+n])
        if hashlib.sha256(body).hexdigest()!=digest:
            raise ValueError(f"Publisher input changed: {n}")
        path.write_bytes(body)
    if hashlib.sha256(path.read_bytes()).hexdigest()!=digest:
        raise ValueError(f"Publisher input hash mismatch: {n}")
subprocess.run(["pdfimages","-f","2","-l","3","mmc1.pdf","plot"],check=True)
subprocess.run([sys.executable,"-B",str(here/"analysis.py")],check=True)
