#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
while read -r sum p; do
  mkdir -p "$(dirname "$p")"
  if [ ! -s "$p" ]; then
    case "$p" in
      inputs/[ab]/*.Z) b="${p##*/}"; u="https://dataportal.eso.org/dataPortal/file/${b%.Z}";;
      inputs/iag.fits) u="https://zenodo.org/records/3598136/files/iag_telfree_solaratlas.fits?download=1";;
      inputs/telluric_reference_atlas.npy) u="https://zenodo.org/records/14674504/files/telluric_reference_atlas.npy?download=1";;
      *) exit 1;;
    esac
    curl --fail --location --retry 2 "$u" -o "$p.part"
    mv "$p.part" "$p"
  fi
done < INPUTS.sha256
sha256sum -c INPUTS.sha256
for p in inputs/[ab]/*.Z; do
  if [ ! -s "${p%.Z}.fits" ]; then
     uncompress -c "$p" > "${p%.Z}.fits.tmp"
     mv "${p%.Z}.fits.tmp" "${p%.Z}.fits"
  fi
done
