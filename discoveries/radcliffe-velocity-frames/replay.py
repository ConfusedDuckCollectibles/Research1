#!/usr/bin/env python3
"""Replay a fixed-input velocity convention check for Wang et al. v1.0."""
import argparse
import csv
from decimal import Decimal
from math import sqrt
from pathlib import Path

import numpy as np


def rows(path, delimiter=","):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter=delimiter))


def figure3(master, source):
    d = Decimal
    old = {x["name"]: x for x in rows(source, "\t")}
    new = [x for x in rows(master) if x["source_key"] == "konietzka"]
    if not new:
        new = [x for x in rows(master) if x["source_key"].startswith("konietzka")]
    assert len(new) == len(old) == 125
    for x in new:
        for i, j in zip(("x_pc", "y_pc", "z_pc", "vx_lsr_kms", "vy_lsr_kms", "vz_lsr_kms"),
                        ("x", "y", "z", "vx", "vy", "vz")):
            assert d(x[i]) == d(old[x["name"]][j]), (x["name"], i)
    print("Unchanged source positions and velocities:", len(new))
    c, s = .5, sqrt(3) / 2
    delta = np.array([1.10*c - 3.16*s, -1.10*s - 3.16*c, -.55])
    t, v, k = [], [], []
    for r in rows(master):
        x, y, z = (float(r[j]) for j in ("x_pc", "y_pc", "z_pc"))
        along, across = c*x + s*y, -s*x + c*y - 300
        if float(r["age_myr"]) < 30 and abs(across) < 100 and -1500 <= along <= 1000 and -400 <= z <= 400:
            u, w, zz = (float(r[j]) for j in ("vx_lsr_kms", "vy_lsr_kms", "vz_lsr_kms"))
            t.append(along / 1000); v.append([c*u + s*w, -s*u + c*w, zz])
            k.append(r["name"] in old and r["source_key"].startswith("konietzka"))
    t, v, k = map(np.asarray, (t, v, k))
    assert len(v) == 111 and k.sum() == 93
    corrected = v + k[:, None] * delta
    print("Figure 3b sample; all / Konietzka:", len(v), k.sum())
    print("Change (along, normal, vertical), km/s:", np.round(delta, 6))
    print("Strict sign reversals:", (v * corrected < 0).sum(axis=0), "zero / nonzero changes:", ((v == 0) != (corrected == 0)).sum(axis=0))
    for label, mask in (("all", np.ones(len(v), dtype=bool)), ("Konietzka", k)):
        for desc, val in (("released", v), ("matched", corrected)):
            slope = np.linalg.lstsq(np.stack((np.ones(mask.sum()), t[mask]), axis=1), val[mask], rcond=None)[0][1]
            print(label, desc, "mean", np.round(val[mask].mean(0), 6), "slope / kpc", np.round(slope, 6))


def orbit_check(labels_path, npz_path):
    from astropy.units import Myr
    from galpy.orbit import Orbit
    from galpy.potential import MWPotential2014

    archive = np.load(npz_path, allow_pickle=False)
    rows_ = rows(labels_path)
    assert np.array_equal(np.array([float(r["id"]) for r in rows_]), archive["cluster_ids"])
    samples = np.array([0, 50, 100, 150, 200, 300, 550])
    time = -np.arange(551) * .1 * Myr
    released = archive["positions_median_pc"][samples]
    variants = np.empty((3, len(samples), len(rows_), 3))
    solar = np.array([11.10, 12.24, 7.25])
    old_solar = np.array([10.0, 15.4, 7.8])
    ages = np.array([float(r["age_myr"]) for r in rows_])
    for j, r in enumerate(rows_):
        x, y, z = (float(r["%s_helio" % a]) for a in "xyz")
        d = np.linalg.norm([x,y,z])
        l, b = np.degrees([np.arctan2(y,x), np.arcsin(z/d)])
        l %= 360
        vel = np.array([float(r[a]) for a in "UVW"])
        should_subtract = old_solar if r["source_catalog"].startswith("konietzka") else solar
        lsr = np.array([float(r[a + "_lsr"]) for a in "UVW"])
        for n, (u_sign, vv) in enumerate(((1, vel), (-1, vel), (-1, lsr-should_subtract))):
            o = Orbit([l,b,d/1000,*vv], lb=True, uvw=True, ro=8.122, vo=236.0,
                      zo=.0208, solarmotion=solar*[u_sign,1,1])
            o.integrate(time, MWPotential2014, method="odeint")
            variants[n,:,j] = 1000*np.column_stack((-o.x(time[samples]), o.y(time[samples]), o.z(time[samples])))
    print("Archive vs +U replay, RMS and max coordinate difference (pc):",
          np.sqrt(np.mean((released-variants[0])**2)), np.max(abs(released-variants[0])))
    assert np.max(abs(released-variants[0])) < .015
    for k,i in enumerate(samples):
        active = ages >= i*.1
        if not active.any(): continue
        for kind, n in (("sign only",1), ("sign + catalog",2)):
            difference = variants[n,k,active] - variants[0,k,active]
            centered = difference - np.mean(difference, axis=0)
            rms = lambda x: np.sqrt(np.mean(np.sum(x*x,axis=1)))
            print(f"{i*.1:4.1f} Myr {kind:14s} n={active.sum():3d}: "
                  f"absolute RMS {rms(difference):.3f} pc, "
                  f"centered RMS {rms(centered):.3f} pc")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs",type=Path)
    p.add_argument("--orbits",action="store_true")
    a = p.parse_args()
    figure3(a.inputs/"master.csv",a.inputs/"clusters.tab")
    if a.orbits:
        orbit_check(a.inputs/"labels.csv",a.inputs/"orbits.npz")
