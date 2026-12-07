#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
root=https://raw.githubusercontent.com/CobayaSampler/bao_data/bb0c1c9009dc76d1391300e169e8df38fd1096db/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb
curl -fsSL "${root}_mean.txt" | awk 'NF==3 && $1 ~ /^[0-9]/ {$1=$1; print}' > mean.txt
curl -fsSL "${root}_cov.txt" | awk 'NF==13 {$1=$1; print}' > cov.txt
printf '%s\n' 'ed299e2f46e34d494aa3fd4071ae77ba3a279619008d46dc4a31b71510a0c403  mean.txt' '252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509  cov.txt' | sha256sum -c
