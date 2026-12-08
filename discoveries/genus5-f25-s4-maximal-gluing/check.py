"""Independent Python profile extraction, using the earlier Prym filter."""
import ast
import contextlib
import io
import pathlib
import re
import sys
sys.path.append(str(pathlib.Path(__file__).resolve().parent.parent/'genus5-f25-s4-prym-torsion'))
import obstruction
out=io.StringIO()
with contextlib.redirect_stdout(out):
    report=obstruction.solve_general((0,1,3,0),True)
assert report==(12,2,[(1,1),(4,4)]),report
for line in out.getvalue().splitlines():
    vec=[ast.literal_eval('('+x+')') for x in re.findall(r'\(([^()]*)\)',line)]
    assert (vec[2][1],vec[3][1])==(-14,-10)
    print(line)
print('all retained cubic-resolvent traces agree')
