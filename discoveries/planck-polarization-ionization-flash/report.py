"""Summarize each replay against its resolution-, helium- and amplitude-matched control."""
import json
import sys

rows = {tuple(a['point']): a for a in map(json.loads, open(sys.argv[1]))}
assert len(rows) == 48
for model in ('no-flash', 'flash', 'minihalos', 'flash-0.09'):
    summary = []
    for key, a in rows.items():
        if key[0] != model:
            continue
        b = rows[('no-flash',) + key[1:]]
        assert abs(a['tau_quad'] - a['tau']) < .0002
        sim_large, sim_mid, _, sim_all = [-2 * (x-y) for x,y in zip(a['ll'], b['ll'])]
        pr = {k:v-b['pr4'][k] for k,v in a['pr4'].items()}
        if key[1:] == (.34, 1, 3.):
            print(model, f"{a['tau']:.6f}", f"PR3 {sim_all:.3f} (mid {sim_mid:.3f})",
                  f"PR4 {pr['full']:.3f} (mid {pr['middle']:.3f})")
        summary.append((sim_all, pr['full']))
    if model != 'no-flash':
        assert min(x[0] for x in summary) > 20
        assert min(x[1] for x in summary) > 23
