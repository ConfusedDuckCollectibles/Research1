#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
while read -r digest path; do
  if [[ ! -f "$path" ]]; then
    curl --retry 2 --fail --location --show-error --silent --get \
      'https://mast.stsci.edu/api/v0.1/Download/file' --data-urlencode "uri=mast:JWST/product/$path" -o "$path.part"
    printf '%s  %s\n' "$digest" "$path.part" | sha256sum --check
    mv "$path.part" "$path"
  fi
done < input.sha256
sha256sum --check input.sha256
