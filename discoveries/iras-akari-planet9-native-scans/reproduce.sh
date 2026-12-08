#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python3 fetch-inputs.py
# Public query workspaces include changing IDs in their summary tables;
# the checksums cover the numerical native tables and ephemeris.
sha256sum -c inputs.sha256
python3 native-geometry.py
python3 geometry4.py
python3 parallax.py
python3 control-summary-check.py
python3 native-fit.py
python3 native-gain.py
python3 direct-sweep.py
python3 direct-band4.py
python3 joint-native.py
python3 wide-sweep.py
