#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
w=$(mktemp -d); trap 'rm -rf "$w"' EXIT
for f in 0 1; do
 ALT_FIELD=$f OPENBLAS_NUM_THREADS=1 python3 scan.py > "$w/g2.$f"
 ALT_FIELD=$f OPENBLAS_NUM_THREADS=1 python3 genus3.py > "$w/g3.$f"
done
diff -u <(grep '^RESULT' "$w/g2.0") <(grep '^RESULT' "$w/g2.1")
diff -u <(grep -E '^(HIST|RETAINED)' "$w/g3.0") <(grep -E '^(HIST|RETAINED)' "$w/g3.1")
cat "$w/g2.0" "$w/g3.0" > "$w/report"
diff -u reference.txt "$w/report"
grep '^RESULT' "$w/g2.0"
grep '^RETAINED' "$w/g3.0"
