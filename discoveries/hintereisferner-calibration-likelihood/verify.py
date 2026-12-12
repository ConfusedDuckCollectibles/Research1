"""Inspect release v1.1.0; use --pymc for a synthetic log-joint replay."""
import argparse, ast, csv, hashlib, io, re, tokenize, zipfile
from pathlib import Path
p = argparse.ArgumentParser()
p.add_argument("archive", type=Path)
p.add_argument("--pymc", action="store_true")
args = p.parse_args()
assert hashlib.sha256(args.archive.read_bytes()).hexdigest() == "f7ece22b4d68f41ba160def40ec037aa19dfb912edc5a2baa1f841c1d32e1285"
z = zipfile.ZipFile(args.archive)
def read(name):
    path, = (s for s in z.namelist() if s.endswith("/"+name))
    return z.read(path).decode()
sources = [read(f"emulator_{w}stage_mcmc.py") for w in ("first","second")]
snows = list(csv.DictReader(io.StringIO(read("HEF-snowlines-1999-2010_manual_filtered.csv"))))
snows = [r for r in snows if "2000-01-01" <= r["LS_DATE"] <= "2010-01-01"]
assert len(snows) == 58
may = sum(r["LS_DATE"][5:7] == "05" for r in snows)
assert may == 7
blocks = []
for i,s in enumerate(sources):
    # The regex is a separate check of the executable statements; reported
    # diagnostics and commented candidate models are not counted as factors.
    str_lines={i for k,_s,(a,_),(b,_),_l in tokenize.generate_tokens(io.StringIO(s).readline) if k==tokenize.STRING and a<b for i in range(a,b+1)}
    plain="\n".join(ln for n,ln in enumerate(s.splitlines(),1) if n not in str_lines)
    assert len(re.findall(r"^        \w+ = pm.Normal\(.*observed=", plain, re.M)) == 3
    assert re.search(r'^        pm.Potential\("balanced_loglike", total_loglike\)',s,re.M)
    a = ast.parse(s)
    season = next(n for n in a.body if isinstance(n,ast.Assign) and n.targets[0].id=="season_lookup")
    assert ast.literal_eval(season.value)[5] == ("summer" if i == 0 else "winter")
    model, = [n for n in ast.walk(a) if isinstance(n,ast.With) and "pm.Model()" in ast.unparse(n.items[0].context_expr)]
    statements = []
    for n in model.body:
        if isinstance(n,ast.Assign) and getattr(n.targets[0], "id", "") == "mb_obs":
            statements = [n]
        elif statements:
            statements.append(n)
            if isinstance(n,ast.Expr) and ast.unparse(n).startswith("pm.Potential"):
                break
    tree = ast.Module(body=statements,type_ignores=[])
    expected = ["0.1 * loglike_alb_std + 0.9 * loglike_mb_std","loglike_tsl_std"][i]
    assert ast.unparse(next(n.value for n in statements if isinstance(n,ast.Assign) and getattr(n.targets[0], "id", "")=="total_loglike")) == expected
    blocks.append(tree)
    print(f"Stage {i+1}: three observed Normal factors plus Potential({expected}).")
print("Stage 2: 7 of 58 snowline records are in May, coded winter.")
if args.pymc:
    import numpy as np
    import pymc as pm
    for i, block in enumerate(blocks):
        with pm.Model() as model:
            # Synthetic standardized residuals, not a glacier posterior.
            mb = pm.Data("synthetic_mb", np.zeros((1,1)))
            tsl = pm.Data("synthetic_tsl", np.zeros(58))
            alb = pm.Data("synthetic_alb", np.zeros(98))
            offsets = pm.Data("offsets",np.zeros(3))
            mu = [offsets[j]+np.zeros(n) for j,n in enumerate((1,58,98))]
            env = dict(pm=pm, geod_data=mb, tsl_data=tsl, alb_data=alb,
                       mu_mb=mu[0], mu_tsl=mu[1], mu_alb=mu[2],
                       mb_obs_unc=1.,sigma_tsl_total=1.,sigma_alb_total=1.,
                       median_mb=0.,std_mb=1.,median_alb=0.,std_alb=1.)
            exec(compile(block,"released-factor-block","exec"),env)
            assert [x.name for x in model.observed_RVs] == ["mb_obs","tsl_obs","alb_obs"]
            full = model.compile_logp()
            potential = model.compile_logp(vars=model.potentials)
            baseline=(full({}), potential({}))
            differences=[]
            for j in range(3):
                pm.set_data({"offsets":np.eye(3)[j]})
                differences.append((full({})-baseline[0],potential({})-baseline[1]))
            expectation = [[(-.95,-.45),(-29.,0.),(-49.05,-.05)],
                           [(-.5,0.),(-29.5,-.5),(-49.,0.)]][i]
            np.testing.assert_allclose(differences,expectation,atol=1e-9,rtol=0)
            print(f"PyMC {pm.__version__} stage {i+1} full / Potential-only Δ log score:",differences)
    import netCDF4 as nc
    alb_name, = (s for s in z.namelist() if s.endswith("/HEF_processed_HRZ-30CC-filter_albedos.nc"))
    with nc.Dataset("observed_albedo.nc", memory=z.read(alb_name)) as d:
        times = d["time"]
        dates = nc.num2date(times[:], times.units, calendar=getattr(times, "calendar", "standard"))
    assert len(dates) == 98 and sum(t.month == 5 for t in dates) == 9
    print("Stage 2: 9 of 98 albedo records are in May, coded winter.")
