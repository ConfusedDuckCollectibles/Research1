#!/usr/bin/env bash
# Run in this directory. Downloads one ~1.3 GB public FITS file at a time.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
curl -fsSL https://arxiv.org/html/2311.01187v1/L9859.svg -o template.svg
curl -fsSL https://arxiv.org/html/2501.18680v1/figs/transmission_spectra_comparison_reductions.png -o visits.png
for f in eureka firefly; do
  curl -fsSL "https://zenodo.org/api/records/14676143/files/L9859b_combined_spectrum_${f}.txt/content" -o "$f.txt"
done
sha256sum -c <<'HASH'
84abfa9108ecfcdee9f181b2b1a2c4abc5b8167cae649e0d7d67de44e1f7f298  eureka.txt
f19aae2de75c095511f7efd5650a1fb31c571bc3431f2affe35091db1b21464d  firefly.txt
bcb9aa27cf6cf134d55b5dc065df26b1c36058bcfeb2f31830b85e229049de43  template.svg
2761697ee1b23e7078f577f3674228a083c7c9b03813a156008ab9130cbc4d6e  visits.png
HASH
python replay.py
sizes=(1312513920 1312905600 1312513920 1312513920)
etags=(621075ec3a1f24895ee89707c709b6e2-26 4b1b187e6b9a71e769f52208283dae75-26 b73f32e32a86aacc1b844ccfe9b75899-26 5d71a2b733bdb4a04c6d5fb3c7f7ab80-26)
for n in 1 2 3 4; do
  f="v$n.fits"
  u="https://stpubdata.s3.amazonaws.com/jwst/public/jw03942/L3/t/o00$n/jw03942-o00${n}_t001_nirspec_f290lp-g395h-s1600a1-sub2048_x1dints.fits"
  curl -fsSL -H "If-Match: \"${etags[n-1]}\"" "$u" -o "$f"
  test "$(wc -c < "$f")" -eq "${sizes[n-1]}"
  python depth.py "$f"
  rm -- "$f"
done
python matching.py
python figcheck.py
python validate.py
