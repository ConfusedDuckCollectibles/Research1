"""Fetch the official Gaia DR4 acceleration shard and replay the targeted check."""
import csv, io, math, urllib.parse, urllib.request
from pathlib import Path
import pyarrow.parquet as pq

sid, outer = 4235731867269159680, 4235732073427592704
url = ("https://cdn.gea.esac.esa.int/Gaia/gdr4/Non-single_stars/NssAccelerationAstro/"
       "data/region=71121/sector_001/NssAccelerationAstro_71121_001_001.parquet")
p = Path("NssAccelerationAstro_71121_001_001.parquet")
if not p.exists():
    p.write_bytes(urllib.request.urlopen(url, timeout=40).read())
r = pq.read_table(p, filters=[("source_id", "=", sid)]).to_pylist()
assert len(r) == 1
r = r[0]
assert r["solution_type"] == "JerkColour" and r["flags"] == 0
t = "https://gaia.ari.uni-heidelberg.de/tap/sync?"
q = urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=(
    "SELECT source_id,ra,dec,astrometry_origin,astrometric_params,radial_velocity,"
    "radial_velocity_error FROM gaiadr4.gaia_source "
    f"WHERE source_id IN ({sid},{outer})")))
rows = {int(a["source_id"]): a for a in csv.DictReader(io.StringIO(
    urllib.request.urlopen(t+q, timeout=40).read().decode()))}
a, b = rows[sid], rows[outer]
assert a["astrometry_origin"] == "nss_acceleration_astro" and a["astrometric_params"] == "2015"
assert abs(float(a["ra"])-r["ra"]) < 1e-10 and abs(float(a["dec"])-r["dec"]) < 1e-10
# Chae et al. v4 Table 3 central projected separation and mass of the wide companion.
s_au, mass = 5786, 1.10
dist_pc = 1000/r["parallax"]
a_max = 4*math.pi**2*mass/s_au**2*1000/dist_pc
amp = math.hypot(r["acceleration_ra"],r["acceleration_dec"])
dvr = float(b["radial_velocity"])-float(a["radial_velocity"])
err = math.hypot(float(b["radial_velocity_error"]),float(a["radial_velocity_error"]))
print(f"Gaia DR4 {sid}: {r['solution_type']}; significance {r['significance']:.2f}; flags {r['flags']}")
print(f"Sky acceleration: {amp:.6f} mas/yr²; wide-companion Newtonian ceiling {a_max:.8f} mas/yr²; ratio {amp/a_max:.0f}")
print(f"Gaia DR4 RV difference (wide A minus B): {dvr:+.6f} ± {err:.6f} km/s")
assert amp/a_max > 10000
