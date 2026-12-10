"""Replay an audit of Figure 4's Lake Zurich score from the pinned CSV."""
import argparse
import hashlib
import io
from pathlib import Path
import numpy as np
from scipy.linalg import eigh, lstsq
from scipy.sparse.csgraph import shortest_path
from scipy.spatial.distance import cdist

DATA_SHA = "4cd5c6e16b575bb348f360fa3de2c1c6024dfe257f5f534ddf5da9645b423ff6"


def load_table(path, fill=False):
    raw = Path(path).read_bytes()
    if hashlib.sha256(raw).hexdigest() != DATA_SHA:
        raise ValueError("Dataset does not match the pinned authors' CSV")
    table = np.genfromtxt(io.BytesIO(raw), delimiter=",", skip_header=1,
                         missing_values="NA", filling_values=np.nan)[12:516, :15]
    assert len(table) == 504
    if fill:
        # Sensitivity only. For the historical run, call this for bounded data
        # so no imputation requires an observation after the evaluation date.
        stop = np.flatnonzero((table[:, 0] == 1996) & (table[:, 1] == 6))[0] + 1
        left, right = table[:stop], table[stop:]
        for partition in (left, right):
            for j in range(2, 15):
                k = np.arange(len(partition))
                ok = np.isfinite(partition[:, j])
                partition[:, j] = np.interp(k, k[ok], partition[ok, j])
    else:
        table = table[np.isfinite(table).all(1)]
        assert len(table) == 500
    return table


def standardize(x):
    return (x - x.mean(0)) / x.std(0, ddof=1)


def embed(x, k=5, independent=False):
    x = standardize(x)
    d = cdist(x, x)
    np.fill_diagonal(d, np.inf)
    adjacent = d <= np.partition(d, k-1, axis=1)[:, [k-1]]
    g = np.where(adjacent | adjacent.T, d, np.inf)
    np.fill_diagonal(g, 0)
    h = shortest_path(g, directed=False, method="D" if independent else "FW")**2
    if not np.isfinite(h).all():
        raise ValueError("Disconnected nearest-neighbor graph")
    b = (h.mean(0)[None, :] + h.mean(1)[:, None] - h.mean() - h)/2
    if independent:
        r, v = np.linalg.eigh(b)
        r, v = r[-3:], v[:, -3:]
    else:
        r, v = eigh(b, subset_by_index=(len(x)-3, len(x)-1))
    return (v * np.sqrt(r))[..., ::-1]


def eigenvalues(x, w=70, independent=False):
    x = standardize(np.column_stack([x[-w:]] + [x[-w-i:-i, 0] for i in range(1, 10)]))
    predictors = np.c_[x[:-1], np.ones(w-1)]
    targets = x[1:]
    out = []
    for i, focal in enumerate(x):
        lib = np.flatnonzero(np.arange(w-1) != i)
        d = np.linalg.norm(x[lib] - focal, axis=1)
        weights = np.exp(-d/d.mean())
        A, B = predictors[lib]*weights[:, None], targets[lib]*weights[:, None]
        if independent:
            slopes = lstsq(A, B, cond=1e-5, lapack_driver="gelsd")[0][:-1]
        else:
            slopes = np.linalg.lstsq(A, B, rcond=1e-5)[0][:-1]
        v = np.linalg.eigvals(slopes.T)
        out.append(v[np.argmax(abs(v))])
    return np.array(out)


def adjust(x, month, mode):
    if mode == "raw":
        return x
    if mode == "harmonic":
        phase = month*np.pi/6
        d = np.c_[np.ones(len(x)), np.sin(phase), np.cos(phase)]
        return x - d@np.linalg.lstsq(d, x, rcond=None)[0]
    statistic = np.mean if mode == "monthly-mean" else np.median
    return x - np.array([statistic(x[month == i], axis=0) for i in range(1, 13)])[month-1]


def summary(a):
    angle = abs(np.angle(a))
    periods = np.divide(2*np.pi, angle, out=np.full(len(a), np.inf), where=angle>0)
    return np.mean(abs(a)), np.median(periods), np.count_nonzero((periods>=11.5)&(periods<=12.5))


def at(table, cut, historical, mode="raw", independent=False, window=70, k=5):
    fit = table[:cut] if historical else table
    obs = adjust(fit[:, 2:], fit[:, 1].astype(int), mode)
    a = eigenvalues(embed(obs, k, independent)[:cut], window, independent)
    return summary(a)


def stable_surrogate():
    phases = np.arange(13)*2*np.pi/13
    cycles = np.arange(225)[:, None]*2*np.pi/12 + phases
    reports = []
    for amplitude in (0, 1):
        results = []
        for seed in range(10):
            rng = np.random.default_rng(202612100 + seed)
            shocks = rng.normal(0, 1, size=(480, 13))[:225]
            mu = amplitude*np.sin(cycles)
            forcing = mu[1:] - 0.4*mu[:-1]
            series = np.zeros_like(shocks)
            series[0] = mu[0] + shocks[0]
            for i, u in enumerate(forcing):
                series[i+1] = 0.4*series[i] + u + shocks[i+1]
            results.append(summary(eigenvalues(embed(series)))[0])
        reports.append((amplitude, float(np.median(results)), int((np.array(results) >= .975).sum())))
    assert reports[0][2] == 0 and reports[1][2] == 8
    return reports


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("authors_csv")
    args = parser.parse_args()
    table = load_table(args.authors_csv)
    print("dataset:", len(table), "complete months")
    cut = np.flatnonzero((table[:, 0] == 1996) & (table[:, 1] == 6))[0]+1
    assert cut == 218
    for historical, expected in [(False, [.9788148502, .8631236416, .9382106068, .9333718671]),
                                  (True, [.9704775916, .9039718252, .8587360787, .8756920027])]:
        for mode, want in zip(("raw", "monthly-mean", "monthly-median", "harmonic"), expected):
            a = at(table, cut, historical, mode)
            b = at(table, cut, historical, mode, independent=True)
            np.testing.assert_allclose(a[:1], [want], atol=2e-8, rtol=0)
            np.testing.assert_allclose(a[:1], b[:1], atol=1e-9, rtol=0)
            assert a[2] == b[2]
            print("past-only" if historical else "full-record", mode,
                  "score=%.8f median period=%.3f annual modes=%d/70" % a)
    start = np.flatnonzero((table[:, 0] == 1988) & (table[:, 1] == 1))[0]
    stop = np.flatnonzero((table[:, 0] == 1994) & (table[:, 1] == 12))[0]
    early = [at(table, c+1, True)[0] for c in range(start, stop+1)]
    assert len(early) == 83 and int((np.array(early)>=.975).sum()) == 55
    print("past-only pre-1995: %d/%d >= .975; median %.8f" %
          (sum(v>=.975 for v in early), len(early), np.median(early)))
    gap = load_table(args.authors_csv, fill=True)
    j = np.flatnonzero((gap[:, 0] == 1996)&(gap[:, 1] == 6))[0]+1
    for past in (False, True):
        f, g = at(gap, j, past), at(gap, j, past, "monthly-mean")
        assert f[0] - g[0] > 0.07
        print("interpolated months", past, "raw=%.8f, month-adjusted=%.8f" % (f[0],g[0]))
    print("stable seasonal controls (amplitude, median score, >=.975 of 10):", stable_surrogate())


if __name__ == "__main__":
    main()
