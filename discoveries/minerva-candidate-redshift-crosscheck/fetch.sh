#!/usr/bin/env bash
set -eu
# Original public data. Caches existing files to avoid repeat downloads.
get() {
    local path="$1" link="$2"; [ -s "$path" ] || { curl -fLsS --retry 2 --max-time 120 "$link" -o "$path.part" && mv "$path.part" "$path"; }
}
b=https://minerva.colorado.edu/data_release_products/uds/catalogs
get uds-catalog.fits "$b/MINERVA-UDSDR0.fits"
get uds-eazy.fits "$b/MINERVA-UDSDR0.eazypy.zout.fits"
v='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J%2FA%2BA%2F691%2FA240%2F'
for spec in 'uds 34.508456%20-5.199438 primeruo primerup' 'cosmos 150.202221%20%2B2.463546 primerco primercp'; do
    read -r area pos srcp srcz <<<"$spec"
    suffix="&-c=$pos&-c.rs=0.8&-out.all"
    get "primer-$area.tsv" "$v$srcp$suffix"
    get "$area-redshift.tsv" "$v$srcz$suffix"
done
mkdir -p filt
for name in F090W F115W F140M F150W F162M F182M F200W F210M F250M F277W F300M F356W F360M F410M F444W F460M; do
    get "filt/$name.xml" "https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=JWST/NIRCam.$name"
done
