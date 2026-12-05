"""Replay the pinned public functions with synthetic inputs; no model files."""
import ast
import sys
from pathlib import Path
from types import SimpleNamespace as NS
import numpy as np
from scipy.interpolate import make_interp_spline, BSpline
from scipy.sparse import csr_matrix

root = Path(sys.argv[1])
def load(file, names, env):
    aa = ast.parse((root / file).read_text())
    aa.body = [x for x in aa.body if getattr(x, "name", None) in names]
    assert len(aa.body) == len(names)
    exec(compile(aa, str(file), "exec"), env)
    return env

maps = load("add_shear_to_data.py",
    {"cubic_spline_sampler", "sample_maps_on_galaxies"},
    dict(np=np, make_interp_spline=make_interp_spline, BSpline=BSpline,
         csr_matrix=csr_matrix, tqdm=lambda a, **k: a))
# Use units with Sigma_crit,ref=1. Requested Sigma_crit=2 -> distance ratio 1/2.
e = load("dataset.py", {"rescale_lens_source_configuration"},
    dict(np=np, sigma_critical=lambda *a: NS(value=2.),
        cosmology=NS(Planck18=None), SIGMA_CRIT_MAP=1.,
        torch=NS(tensor=np.array, float32=np.float32)))
args = NS(zl=.305, zs=1.0, default_zl=.305, default_zs=2.28,
          apply_intrinsic_ell=1, verbose=False)
X = np.ones((1, 4, 4))
raw, rejection = maps["sample_maps_on_galaxies"](
    .08*X, .04*X, .60*X, np.array([.5]), np.array([.5]), npix=4, thresh_k=.7)
got = e["rescale_lens_source_configuration"](args)(raw.copy())
correct, _ = maps["sample_maps_on_galaxies"](
    .04*X, .02*X, .30*X, np.array([.5]), np.array([.5]), npix=4, thresh_k=.7)
assert np.allclose(raw[0,:,2,2], [.2,.1]) and np.allclose(rejection,0)
assert np.allclose(got[0,:,2,2], [.1,.05])
assert np.allclose(correct[0,:,2,2], [2/35,1/35])
print("reference", raw[0,:,2,2], "pinned post-reduction rescale", got[0,:,2,2],
      "resize before reduction", correct[0,:,2,2])
print("amplitude ratio", got[0,0,2,2]/correct[0,0,2,2])
