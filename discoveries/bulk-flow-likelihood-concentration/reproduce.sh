#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
stage=$(mktemp -d)
trap 'rm -rf "$stage"' EXIT
cd "$stage"
curl -fLsS --retry 2 'https://arxiv.org/src/2612.07462v1' -o source.tar.gz
curl -fLsS --retry 2 'https://arxiv.org/pdf/2612.07462v1' -o paper.pdf
sha256sum -c <<'EOF'
de06e48f7d54397c236163659c5ca936dada87c6eb737b49271c214fc6bb762d  source.tar.gz
745b2c7d1ad57062ba438b16011cac17f89591700b0c9953808fe80a3cc76d25  paper.pdf
EOF
tar -xzf source.tar.gz figures/sel_bf_all.pdf
echo 'fe33ef1864c2739644747814b15bfe2fc903ed787e2a98afcb879e74e28e2171  figures/sel_bf_all.pdf' | sha256sum -c
python "$here/audit_native.py" figures/sel_bf_all.pdf > native.json
python "$here/audit_embedded.py" paper.pdf > embedded.json
python - "$here" <<'PY'
import json,sys,pathlib
r=json.loads(pathlib.Path('native.json').read_text())
s=json.loads(pathlib.Path('embedded.json').read_text())
k=json.loads((pathlib.Path(sys.argv[1])/'results.json').read_text())
assert r['n']==s['n']==k['n']==1000
for x in ('best_chi2','ess','top2_weight','top3_weight','top10_weight'):
    assert abs(r[x]-s[x])<1e-4, (x,r[x],s[x])
    assert abs(r[x]-k[x])<1e-7, (x,r[x],k[x])
print(json.dumps(r,indent=2))
PY
