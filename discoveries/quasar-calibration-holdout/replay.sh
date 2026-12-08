#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
curl -fLsS --retry 2 https://arxiv.org/src/2612.07714v1 -o favale-src.tar
tar xzf favale-src.tar figs/L20param.pdf figs/D24param.pdf
sha256sum -c <<'HASHES'
56d93d31868894c766ad2d5998ccccd1572d3fb92f5f25480ad2973cad42d9c1  figs/L20param.pdf
de293b1178abc43fef11fcd9fba4e397eabd50140a9aedd630a044ca534410a9  figs/D24param.pdf
HASHES
curl -fLsS --retry 2 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2BA/642/A150/table3&-out.all=1&-out.max=unlimited' -o l20.tsv
python figures.py figs/L20param.pdf figs/D24param.pdf
python catalog.py l20.tsv
python validation.py l20.tsv
python direct_fit.py l20.tsv
