#!/bin/sh
set -eu
base=https://archive.stsci.edu/missions/hlsp/frontier/abell2744/models
curl -fLsS "$base/cats/v4.1/hlsp_frontier_model_abell2744_cats_v4.1_kappa.fits" -o kappa.fits
curl -fLsS "$base/diego/v4.1/hlsp_frontier_model_abell2744_diego_v4.1_kappa.fits" -o diego.fits
curl -fLsS 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J%2FApJS%2F270%2F7%2Fcatalog&-out.max=unlimited&-out=RAJ2000,DEJ2000,zph,f115w,f150w,e_f115w,e_f150w,UsePhot' -o dr2data.tsv
# VizieR headers include a retrieval timestamp; check required row count in proxy.py.
printf '%s\n' 'bd1cf25162bd71ced4f8b75d063713b12d4054e83e409e8fd48e98205597d47b  kappa.fits' 'fc69015ea0eb7430043d010db1fc0096736c118207a3eedccba6da93742e4990  diego.fits' | sha256sum -c -
