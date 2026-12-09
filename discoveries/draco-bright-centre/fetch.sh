#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
ADQL="SELECT source_id,ra,dec,parallax,parallax_error,pmra,pmra_error,pmdec,pmdec_error,pmra_pmdec_corr,phot_g_mean_mag,bp_rp,ruwe FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',260.0521,57.9153,0.80)) AND phot_g_mean_mag<21"
curl -fLsS -G 'https://gea.esac.esa.int/tap-server/tap/sync' --data-urlencode "REQUEST=doQuery" --data-urlencode "LANG=ADQL" --data-urlencode "FORMAT=csv" --data-urlencode "QUERY=$ADQL" -o gaia-esa.csv
for f in draco_G26_dataset draco_W23_dataset; do
 curl -fLsS "https://zenodo.org/records/20142437/files/$f.csv?download=1" -o "$f.csv"
done
test "$(wc -l < gaia-esa.csv)" -eq 14667
sha256sum draco_G26_dataset.csv draco_W23_dataset.csv
