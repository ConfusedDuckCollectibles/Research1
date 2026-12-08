#!/usr/bin/env bash
set -euo pipefail
python -c "import sys; sys.exit(0 if __debug__ else 2)"
python -u preamble_audit.py
python -u independent_quotients.py
python -u screen.py 3.44 --windows 0-25,25-45 --jobs 2 | tee fresh-base.log
python -u screen.py 3.44 --windows 67-78,78-89,89-100 --jobs 2 | tee fresh-base-tail.log
python stitch_base.py
python -u durable_cells.py 3.44 --jobs 2 --only 45,46,47,57,58,59,60,61,63,64
python -u durable_cells.py 3.44 --jobs 2 --only 52,53,54 --four --carry
python -u subcell.py 3.44 49
python -u durable_cells.py 3.44 --jobs 2 --only 48,50 --four --carry --wheel
python -u reserve_scan.py 3.44 9880 62 --fused
python -u subcell_route47.py 3.44 51
python -u subcell_route47.py 3.44 55
for i in 56 65; do
    for j in 0 1 2 3; do
        python -u subcell_parallel.py 3.44 "$i" --quarter "$j"
    done
done
python -u subcell_parallel.py 3.44 66 --quarter 0
for j in 1 2 3 4; do
    python -u subcell_parallel.py 3.44 66 --quarter "$j" --no-reserve
done
python mix_receipts.py 3.44 9880 \
    checkpoints-86-25-9880 checkpoints-86-25-9880-four-carry \
    checkpoints-86-25-9880-four-carry-wheel checkpoints-86-25-9880-reserve-fused \
    checkpoints-86-25-9880-route47 --seed fresh-base-stitched.log --write fresh-proof.json
python audit_recipe.py fresh-proof.json
python compare_receipts.py c344-mixed-proof.json fresh-proof.json
