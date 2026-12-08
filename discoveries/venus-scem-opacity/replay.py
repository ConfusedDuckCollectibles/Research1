"""Audit pinned Venus-SCEM model; use a reviewed local copy of its public source."""
import argparse
import ast
import math
from pathlib import Path
import sys

parser = argparse.ArgumentParser()
parser.add_argument('model', type=Path, help='Pinned model/run_Venus_evolution.py')
args = parser.parse_args()
path = args.model.resolve()
# Stop before the upstream Monte Carlo loop and its output writer.
src = path.read_text().split('all_solutions = pd.DataFrame', 1)[0]
assert 'def run_Venus_evolution(' in src and 'all_solutions' not in src
# Legacy scipy.special.sph_harm swaps the two angles in the newer API.
src = src.replace('from scipy.special import sph_harm',
                  'from scipy.special import sph_harm_y\n'
                  'def sph_harm(m,n,theta,phi): return sph_harm_y(n,m,phi,theta)')
# Scalar extraction preserves the model value on modern NumPy.
src = src.replace('float(interp_albedo([sig_albedo, S]))',
                  'interp_albedo([sig_albedo, S]).item()')
tree = ast.parse(src)
# Replace relative input paths only, to allow running in any scratch directory.
for node in ast.walk(tree):
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        if node.value.startswith('../input_data/'):
            node.value = str(path.parent / 'input_data' / Path(node.value).name)
check = path.parent / 'input_data' / 'albedo_Yang_matrix.npy'
assert check.is_file(), check
source_args = ['source', '0', 'Andrade', str(500*31536000), '.2', '2', '2',
               '.001', '3.99', '86400', str(400*86400), '0', '180', '10',
               '150', '10', '10', '.24e-4', '.443e-4', '300', '.01',
               '.001', '.001']
env = {}
saved = sys.argv
try:
    sys.argv = source_args
    exec(compile(tree, str(path), 'exec'), env)
finally:
    sys.argv = saved

ode_original = env['solve_ivp']
model = env['run_Venus_evolution']
C, g, bar = (env[x] for x in ('C','g','bar'))

def trial(pressure, opacity, limit, profile):
    def solver(*a, **k):
        if profile != 'default':
            k.update(method=profile, rtol=1e-8, atol=1e-11, max_step=2e6)
        return ode_original(*a, **k)
    env['solve_ivp'] = solver
    env['S_RG'] = limit
    ps = pressure*bar
    tau_lw = ps*env['kappa_lw']/g
    # Fixed at the *baseline* optical depth; thin-file coefficient is 0.42e-4.
    tau_sw = {'config':ps*(.42e-4 if pressure==.5 else env['kappa_sw'])/g,
              'fixed':2*bar*env['kappa_sw']/g}[opacity]
    w, ob, h, _ = model(1e6, C*2*math.pi/(80*86400), math.radians(145),
                        tau_lw, tau_sw, ps, 10., 10.1, 10.,
                        env['tau_lw_Venus'], env['tau_sw_Venus'], 10., .001)
    assert len(w)==len(ob)==len(h)==len(env['t_eval'])
    ts = env['t_eval'][h==1]
    assert len(ts)>0 and all(abs((b-a)-1e6)<.01 for a,b in zip(ts,ts[1:]))
    duration = (ts[-1]-ts[0])/1e9
    signed = math.copysign(2*math.pi/abs(w[-1]*86400),
                           w[-1]*math.cos(math.radians(ob[-1])))
    return duration,signed,tau_sw

print('bar,opacity,threshold,solver,habitable_Gyr,signed_rotation_days,tau_sw',flush=True)
for p, op, f in [(2,'config',300),(.5,'config',300),(.5,'fixed',300),
                 (.5,'config',320),(.5,'fixed',320)]:
    for method in ('default','BDF','Radau'):
        d, sp, tau = trial(p,op,f,method)
        print(f'{p},{op},{f},{method},{d:.3f},{sp:.6f},{tau:.6f}',flush=True)
        if op=='fixed' and method!='default':
            assert d>1 and -251 < sp < -239
