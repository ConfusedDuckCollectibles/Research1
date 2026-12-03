#!/usr/bin/env bash
set -euo pipefail
src="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
cd "$work"
base=https://ars.els-cdn.com/content/image/1-s2.0-S0140673626004599-gr3
curl -fsSL --max-time 45 "$base.jpg" -o gr3.jpg
curl -fsSL --max-time 45 "${base}_lrg.jpg" -o gr3_lrg.jpg
python "$src/digitize.py"
python "$src/verify_sign.py"
