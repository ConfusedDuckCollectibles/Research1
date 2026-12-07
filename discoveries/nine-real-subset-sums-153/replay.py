"""Solver-free batch replay: regenerate catalogue and check exact rational shard certificates."""
import contextlib
import multiprocessing as mp
from pathlib import Path
import sys
import traceback
from functools import partial

base=Path(__file__).resolve().parent
path=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else base
source=(base/'verify.py').read_text()
i=source.index('from fractions import Fraction')
ns={'__name__':'_verifier_153'}
exec(compile(source[:i],'verifier-catalogue','exec'),ns)
tail=compile(source[i:],'verifier-exact','exec')

def run(index):
    try:
        sys.argv=['verify_153_experimental.py',str(path/f'root-{index}.jsonl'),str(index),str(index+1)]
        scope=dict(ns)
        with (path/f'check-{index}.log').open('w') as out, contextlib.redirect_stdout(out):
            exec(tail,scope)
        print("VERIFIED",index,dict(scope['events']),flush=True)
        return True
    except Exception:
        (path/f'error-{index}.log').write_text(traceback.format_exc())
        print("FAILED",index,flush=True)
        return False
if __name__=='__main__':
    todo=sorted([int(f.stem.split('-')[-1]) for f in path.glob('root-*.jsonl') if b'["complete",' in f.read_bytes()[-400:]])
    if '--require-all' in sys.argv:
        assert todo==list(range(45))
    print("Replay indices",todo,flush=True)
    with mp.get_context('fork').Pool(4) as pool:
        done=pool.map(run,todo)
    assert all(done)
    print('CHECKED',len(todo),'of 45',flush=True)
