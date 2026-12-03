#!/usr/bin/env bash
set -euo pipefail
src="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
run="$(mktemp -d)"
trap 'rm -rf "$run"' EXIT
cd "$run"
mkdir paper Figures_Official old
curl -fsSL 'https://arxiv.org/src/2504.11439v1' -o old.tar.gz
tar -xzf old.tar.gz -C old chi2_corr.pdf
curl -fsSL 'https://arxiv.org/src/2504.11439v2' -o paper.tar.gz
tar -xzf paper.tar.gz -C paper chi2_corr_nocorr2.pdf
curl -fsSL 'https://link.springer.com/content/pdf/10.1140/epjc/s10052-026-15587-2.pdf' -o fit.pdf
curl -fsSL 'https://arxiv.org/src/2505.24797v2' -o padme.tar.gz
tar -xzf padme.tar.gz Figures_Official/Fig24_gR_PvalueMinimum_ASF.pdf
echo 'd8a95e1c96da0f7edd5ceb0d1681c9408a2ad1f80d71cfc7a75b7b344954f0ee  Figures_Official/Fig24_gR_PvalueMinimum_ASF.pdf' | sha256sum -c -
pdftoppm -r 900 -f 5 -l 5 -png -singlefile fit.pdf raster
export OPENBLAS_NUM_THREADS=1
python "$src/original_curve.py"
python "$src/figure_check.py"
python "$src/extract.py"
python "$src/fit_scan.py"
python "$src/profile.py"
