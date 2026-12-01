#!/usr/bin/env bash
# Usage: bash replay_archive.sh /path/to/CPCG.zip [stride]
set -euo pipefail
SOURCE="$(cd "$(dirname "$0")" && pwd)"
ARCHIVE="$(realpath "${1:?specify archive path}")"
STRIDE="${2:-10}"
WORK="$(mktemp -d "${IO_REPLAY_TMPDIR:-$PWD}/io-replay.XXXXXX")"
trap 'rm -f "$WORK"/current.h5 "$WORK"/current.toml; rmdir "$WORK"' EXIT
export OPENBLAS_NUM_THREADS=1
python - "$ARCHIVE" <<'PY'
import hashlib,sys
with open(sys.argv[1],'rb') as f: assert hashlib.file_digest(f,'md5').hexdigest()=='396320c863e4566f93e9eb62886b9389','unexpected source archive'
PY
for h in yes no; do
 if [[ $h == yes ]]; then stem=io_magma_ocean; else stem=io_no_magma_ocean; fi
 python - "$ARCHIVE" "$stem" "$WORK" <<'PY'
import pathlib,shutil,sys,zipfile
archive,stem,out=sys.argv[1:];out=pathlib.Path(out)
with zipfile.ZipFile(archive) as z:
 for member,dest in [(f'input/input_{stem}.txt','current.toml'),
   (f'data/test_{stem}_with_libration_gravity_v4.h5','current.h5')]:
  with z.open(member) as src,(out/dest).open('wb') as dst: shutil.copyfileobj(src,dst,4*2**20)
  assert (out/dest).stat().st_size==z.getinfo(member).file_size
PY
 python "$SOURCE/late_reweight.py" "$h" "$WORK/current.h5" --config "$WORK/current.toml" --stride "$STRIDE" --out "late-$h.json"
 if [[ "$h" == yes ]]; then
  python "$SOURCE/full_ocean_check.py" "$WORK/current.h5" --out ocean-unthinned.json
 fi
 rm "$WORK/current.h5" "$WORK/current.toml"
done
python "$SOURCE/summarize.py" > replay-summary.json
