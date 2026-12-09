"""Public-profile redshift-bin sensitivity test; not a feedback posterior refit."""
import hashlib, itertools, tempfile
from pathlib import Path
from urllib.request import urlretrieve
import numpy as np

URL = "https://zenodo.org/records/21289019/files/"
FILES = {
    "fig13_14_redshift_profiles.npz": "276100fedf19ef83ce56c376e7aa8692",
    "fig21_ngc_vs_sgc.npz": "63a78ae84a972c1457197f533645651d",
}

def load(folder, name):
    p = folder / name
    if not p.is_file():
        urlretrieve(URL + name + "?download=1", p)
    assert hashlib.md5(p.read_bytes()).hexdigest() == FILES[name]
    with np.load(p, allow_pickle=False) as z:
        return {k: z[k] for k in z.files}

def audit(folder):
    raw, caps = [load(folder, name) for name in FILES]
    y = raw["combined_T"]
    cov = raw["combined_cov"]
    r = raw["combined_R"]
    assert np.allclose(r[:5], [1, 1.625, 2.25, 2.875, 3.5])
    Z = np.column_stack([raw[f"z{j}_T"] for j in range(1,5)])
    n, s = caps["z2_NGC_T"], caps["z2_SGC_T"]
    capmix = np.linalg.lstsq(np.column_stack([n,s]), Z[:,1], rcond=None)[0]
    res = np.max(np.abs(np.column_stack([n,s])@capmix - Z[:,1]))
    L = np.linalg.cholesky(cov)
    beta = np.linalg.lstsq(np.linalg.solve(L,Z),np.linalg.solve(L,y),rcond=None)[0]
    assert np.all(beta>0) and np.all(capmix>0)
    counts = np.array([557590,857243,683518,278519], dtype=float)
    by_count = counts / counts.sum()
    # Figure 3, S19 LRG panel. Both curves divide by the same self-fit.
    # Relative vertical offsets therefore give held-out median / observed.
    yzero = 343.5
    data_px = np.array([253.5,255.5,253.5,256.5,267.5])
    model_px = np.array([210.5,206.5,205.5,206.5,210.])
    ratio = (yzero-model_px)/(yzero-data_px)
    def amplitude(profile, model, k):
        C = cov[:k,:k]; x = model[:k]; f = profile[:k]
        b = np.linalg.solve(C,x)
        a = b@f/(b@x)
        B = np.linalg.cholesky(C)
        xx,ff = np.linalg.solve(B,x),np.linalg.solve(B,f)
        assert np.isclose(a,xx@ff/(xx@xx),rtol=1e-11,atol=1e-12)
        return a
    model = y[:5]*ratio
    print("Fitted bin coefficients:",beta, "count weights:",by_count)
    print("Combined-model whitened discrepancies (fitted and count):",
          *[np.linalg.norm(np.linalg.solve(L,Z@w-y)) for w in (beta,by_count)])
    print("z2 sky-cap coefficients:",capmix, "max profile residual:",res)
    print("Smallest 5 model/data ratios from Figure 3:",ratio)
    max_small_convex = np.max(Z[:3,[0,2,3]],axis=1)/y[:3]-1
    print("Largest relative increase by arbitrary convex mix without z2 at inner 3:", max_small_convex)
    for label,w in [("profile-fit",beta),("counts",by_count)]:
        swap = w[1]*capmix[1]*(n-s)
        # Drop bin and renormalize the remaining coefficients. Preserve baseline
        # release-versus-reconstruction residual, not a change in measurement.
        not2 = w.copy();not2[1]=0
        drop = Z@(not2/not2.sum()-w/w.sum())
        print(label,"relative aperture shifts N-for-S:",(swap/y)[:5])
        for k in (3,5):
            print(k,"baseline and amplitude change swap/drop:",
                  amplitude(y,model,k), amplitude(swap,model,k),amplitude(drop,model,k))
        shifts=[]
        for dd in itertools.product((-2,2),repeat=5):
            for mm in itertools.product((-2,2),repeat=5):
                m=y[:5]*(yzero-model_px-np.array(mm))/(yzero-data_px-np.array(dd))
                shifts.append([amplitude(swap,m,5),amplitude(drop,m,5)])
        shifts=np.array(shifts)
        print("±2 px corner stress tests (min/max swap, drop):",shifts.min(axis=0),shifts.max(axis=0))
        assert np.max(np.abs(shifts)) < .05

if __name__ == "__main__":
    import sys
    if len(sys.argv)>1:
        audit(Path(sys.argv[1]))
    else:
        with tempfile.TemporaryDirectory() as d:
            audit(Path(d))
