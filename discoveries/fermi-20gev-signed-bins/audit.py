#!/usr/bin/env python3
"""Replay the signed-bin classification and penalty floor from public JSON."""
import argparse
import hashlib
import json
from decimal import Decimal as D
from pathlib import Path
from urllib.request import urlopen

REV = "9a854153f6b27dc1c7c64ddbbd745321a47dd44e"
BASE = f"https://raw.githubusercontent.com/trinitystenhouse/Totani-Reanalysis/{REV}/"
ROB = "Totani_reanalysis/robustness/"
FILES = {
    "envelope/ENVELOPE.json": "bbcc3d1aad1f8bdd0bc193c8fb8323613e23759228ec24d5391dff5fd099a15c",
    "envelope/DM_FITS.json": "f4495c13aa43633fa3c281ef8dea2e77e9ba59762f6214a48844aa161d412119",
    "null_mocks/null_stage2_report.json": "c16375b5be1fbbdb883ddb786418cdc337aee8f519aef95d3ef8dfdf18607a4f",
}


def read(fname, repo):
    path = ROB + fname
    if repo is None:
        with urlopen(BASE + path, timeout=20) as r:
            raw = r.read()
    else:
        raw = (repo / path).read_bytes()
    assert hashlib.sha256(raw).hexdigest() == FILES[fname], path
    return json.loads(raw, parse_float=D, parse_constant=lambda _: None)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--upstream", type=Path, help="Local copy of the pinned public repository")
    a = p.parse_args()
    data=read("envelope/ENVELOPE.json",a.upstream)
    published=read("envelope/DM_FITS.json",a.upstream)
    spectra={m["id"]:m for m in data["members"]}
    print("Two rows marked full/comparable although negative bins are absent from the fit:")
    for name in ("fig6/ours","fig6/cholis_44c35636"):
        m=next(x for x in published["members"] if x["id"]==name)
        assert m["chi2_nu_comparable"] and m["bins_present"]==list(range(13))
        spec=spectra[name]["spectrum_e2dnde"]
        missing=set(m["bins_present"])-set(m["bins_in_fit"])
        negative={i for i,y in enumerate(spec["p50"]) if y<0}
        assert missing==negative and len(negative)>0
        z={i:-2*spec["p50"][i]/(spec["p84"][i]-spec["p16"][i]) for i in sorted(negative)}
        floor=sum(v*v for v in z.values())
        print(f"{name}: omitted {sorted(missing)}, standardized magnitudes",
              ", ".join(f"{v:.6f}" for v in z.values()),f"; extra signed-bin chi^2 >= {floor:.6f}")
        for ch in ("bb","WW"):
            old=m["fits"][ch]["chi2"]
            print(f"  {ch}: archived positive-only chi^2 {old:.6f}; compatible-summary lower bound {old+floor:.6f}")
    mocks=read("null_mocks/null_stage2_report.json",a.upstream)["null"]
    print("\nLikelihood-gain rank among each set of 50 foreground-only realisations:")
    for key,name in [("fig6_chz|ours","fig6/ours"),("giem|chz","fig6/cholis_44c35636")]:
        obs=spectra[name]["two_dlnl"]["band_10_40"]
        vals=mocks[key]["two_dlnl_10_40"]
        exceed=sum(v>=obs for v in vals)
        print(f"{key}: data {obs}; {exceed}/{len(vals)} mock scores >= data; add-one rank {(D(exceed+1)/D(len(vals)+1)):.6f}")


if __name__=="__main__":
    main()
