#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
if [ ! -f fig13.svg ]; then
  curl --fail --silent --show-error --location 'https://arxiv.org/html/2612.13025v1/EPIC212700926_v416_pair1_TLSi01_TLSi02_observed_ttvfast_oc_paper_version2.svg' -o fig13.svg
fi
printf '%s  %s\n' a973433910436c30bc28be60d826e6dd70778df3444084ff6ef3f0ff789d6955 fig13.svg | sha256sum --check
python svg.py
python sep.py
for e in 0 .018 .024; do python bary.py "$e"; done
for e in .018 .024; do python tilt.py "$e"; done
python - <<'PY'
from svg import parse
import numpy as np
t, oc, e = parse()
assert np.allclose(np.sqrt(np.mean(oc*oc,axis=0)),[1.31,2.41],atol=.006)
x=np.arange(7)-3; s=e.mean(axis=2)
score=sum(np.sum(((y-np.polyval(np.polyfit(x,y,1,w=1/w),x))/w)**2) for y,w in zip((t-t.mean(axis=0)).T*1440,s.T))
assert abs(score-8.83717)<.0002
print("Independent linear timing reference:",round(score,4))
PY
