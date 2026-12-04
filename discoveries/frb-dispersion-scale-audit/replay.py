"""Replay the printed-equation audit; passed public inputs stay outside the repo."""
import argparse
import contextlib
import csv
import io
import math
import re
from pathlib import Path

from lxml import html

cli = argparse.ArgumentParser()
cli.add_argument("catalog", type=Path)
cli.add_argument("gao_html", type=Path)
cli.add_argument("--ne2025", action="store_true")
args = cli.parse_args()

def passes_catalog(row):
    return (not row["repeater_name"]
            and all(row[k] == "0" for k in
                    ("excluded_flag", "sidelobe_flag", "citizen_science_flag"))
            and float(row["bonsai_snr"]) > 12
            and float(row["dm_fitb"]) >= 100
            and math.isfinite(float(row["scat_time"]))
            and float(row["fluence"]) > .1)

selected = {}
rows = 0
with args.catalog.open(newline="") as source:
    for row in csv.DictReader(source):
        if passes_catalog(row):
            rows += 1
            selected.setdefault(row["tns_name"], row)
print(f"Catalog before the NE2025 cut: {rows} rows and {len(selected)} names")
assert (rows, len(selected)) == (2044, 1893)

hosts = {}
root = html.fromstring(args.gao_html.read_bytes())
for row in root.xpath("//table//tr"):
    values = [" ".join(td.text_content().split()) for td in row.xpath("./td")]
    if len(values) >= 6 and re.fullmatch(r"FRB\d{8}[A-Z]?\*?", values[1]):
        name = values[1].rstrip("*")
        assert name not in hosts
        hosts[name] = float(values[4]), float(values[5])
assert len(hosts) == 115
hits = sorted(name for name in set(hosts) & set(selected)
              if hosts[name][1] > .01 and name != "FRB20221027A")
assert len(hits) == 9

if args.ne2025:
    from mwprop.nemod.NE2025 import ne2025

print("burst, host z, CHIME DM, host-table DM, optional Galactic DM at 50/100 kpc")
for name in hits:
    row = selected[name]
    a, (b, z) = float(row["dm_fitb"]), hosts[name]
    assert abs(a-b) < 1
    model_values = []
    if args.ne2025:
        with contextlib.redirect_stdout(io.StringIO()):
            model_values = [float(ne2025(float(row["gl"]), float(row["gb"]), d, -1,
                                         classic=False)[1]["DM"])
                            for d in (50, 100)]
        assert min(a,b) > max(model_values)
    print(name, z, round(a, 6), b, *(round(x, 6) for x in model_values))

# Integrate on log X, where X is the ratio of DM to the Eq. (20) scale.
s = .58
factor = math.exp(s*s/2)
def f(q):
    return math.exp(q-q*q/(2*s*s))/(s*math.sqrt(2*math.pi))
step = .001
moment = step*math.fsum(f(-12+step*(k+.5)) for k in range(24000))
assert abs(factor-moment) < 1e-10
d = .038*factor
print(f"Mean/median = {factor:.9f}, quadrature = {moment:.9f}, normalization = {d:.9f}")
print(f"For the paper's reference cosmology, physical ratio = {.022398*.94/.6719:.9f}")
