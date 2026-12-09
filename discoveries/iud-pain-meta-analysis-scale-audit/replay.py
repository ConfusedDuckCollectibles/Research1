import argparse
import hashlib
from pathlib import Path
import subprocess
import sys

p=argparse.ArgumentParser()
p.add_argument("--cache",type=Path,default=Path("source-cache"))
a=p.parse_args()
a.cache.mkdir(exist_ok=True,parents=True)
base="https://raw.githubusercontent.com/jackieroger/meta_analysis_paper/90d3b7157a1ac3ae23582936bfaffccf9bebfd1f/"
files=[
    ("meta-analysis%20data.xlsx","trials.xlsx","66015551b63317751aa6b41b6c979c0a0d28020c4aedac311f6493f237aac56f"),
    ("01_analyze_pain_scores.Rmd","author-analysis.Rmd","40c8a850f113ae7970b7ffa78991ebe285e40e6bfd41ee4702ada1066247f96a")
]
for uri,name,expected in files:
    f=a.cache/name
    if not f.exists():
        raw=subprocess.check_output(["curl","-fLsS","--max-time","50",base+uri])
        if hashlib.sha256(raw).hexdigest()!=expected:
            raise ValueError(f"Public source changed: {name}")
        f.write_bytes(raw)
    if hashlib.sha256(f.read_bytes()).hexdigest()!=expected:
        raise ValueError(f"Cached source hash mismatch: {name}")
source=(a.cache/"author-analysis.Rmd").read_text()
for token in ("sqrt(pb_n)", "sqrt(c_n)", "Upper 95 CI of median", "Median, Mean"):
    assert token in source
subprocess.run([sys.executable,"-B",str(Path(__file__).resolve().parent/"analyze.py"),str(a.cache/"trials.xlsx")],check=True)
