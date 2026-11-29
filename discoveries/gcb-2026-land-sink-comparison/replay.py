"""Replay the Global Carbon Budget 2026 land-sink comparison, no dependencies."""
import hashlib
from decimal import Decimal as D
from pathlib import Path
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile

EXPECTED = "b46051d3f255eb39f74c60f3c1a20450d36795a34865bb2dfb90949c0bf3e4a2"


def read_cells(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == EXPECTED, "Workbook edition mismatch"
    with ZipFile(path) as z:
        sheet = ET.fromstring(z.read("xl/worksheets/sheet2.xml"))
    cells = {c.attrib["r"]: c.findtext("{*}v") for c in sheet.findall(".//{*}sheetData/{*}row/{*}c")}
    rows = {}
    # Workbook pinned above: sheet2 is Global Carbon Budget; A:H, rows 23:90.
    for row in range(23, 91):
        y, fossil, land_use, air, ocean, land, cement, imbalance = (
            D(cells[f"{col}{row}"]) for col in "ABCDEFGH"
        )
        residual_net = fossil - cement - air - ocean
        residual = residual_net + land_use
        assert abs(residual - land - imbalance) < D("1e-10"), y
        rows[int(y)] = (land, residual, residual_net, imbalance)
    assert list(rows) == list(range(1959, 2027))
    return rows


def replay(path):
    rows = read_cells(path)
    print("Year: model gross (2026 unavailable), residual gross, residual net, book imbalance (GtC/yr)")
    for y in range(2024, 2027):
        print(y, *("NA" if y == 2026 and i == 0 else f"{x:+.6f}" for i, x in enumerate(rows[y])))
    model24, gross24, _, _ = rows[2024]
    model25, gross25, net25, gap25 = rows[2025]
    _, gross26, net26, _ = rows[2026]
    print(f"Cross-method change, 2025–26: {gross26-model25:+.6f}")
    print(f"Same residual, 2025–26 gross:  {gross26-gross25:+.6f}")
    print(f"Same residual, 2025–26 net:    {net26-net25:+.6f}")
    print(f"2025 gap causing difference:  {gap25:+.6f}")
    print(f"2024–25 gross model/residual rebound: {model25-model24:+.6f} / {gross25-gross24:+.6f}")
    print(f"Method gap's share of the 2024–25 gross residual rebound: {(gross25-gross24-model25+model24)/(gross25-gross24):.1%}")
    prior = range(1959, 2026)
    for i, name in enumerate(("model gross", "residual gross", "residual net")):
        ranked = sorted(prior, key=lambda y: rows[y][i], reverse=True)
        ch = sorted(range(1960, 2026), key=lambda y: rows[y][i]-rows[y-1][i], reverse=True)
        print(f"2025 rank {name}: level {ranked.index(2025)+1}/67; gain {ch.index(2025)+1}/66")
        print("  Highest, next:", *((y, f"{rows[y][i]:.6f}") for y in ranked[:2]))


if __name__ == "__main__":
    replay(Path(sys.argv[1]))
