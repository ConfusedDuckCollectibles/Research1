"""Recompute the daily and six-hour checks from public NASA/JPL Horizons data."""
import csv
import io
import math
import time
import urllib.error
import urllib.parse
import urllib.request

API = 'https://ssd.jpl.nasa.gov/api/horizons.api'
S = 1366.0


def fetch(year, interval, table):
    opts = dict(COMMAND='399', CENTER='500@10', EPHEM_TYPE='VECTORS',
                START_TIME=f'{year}-Jan-01', STOP_TIME=f'{year+1}-Jan-01',
                STEP_SIZE=interval, OUT_UNITS='AU-D', CSV_FORMAT='YES',
                VEC_CORR='NONE', VEC_TABLE=str(table))
    url = API + '?' + urllib.parse.urlencode(
        {'format': 'text', **{k: f"'{v}'" for k, v in opts.items()}})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=30) as reply:
                data = reply.read().decode('ascii')
            break
        except (urllib.error.URLError, TimeoutError):
            if attempt == 3:
                raise
            time.sleep(2 ** attempt)
    h, data = data.split('$$SOE', 1)
    assert 'Earth (399)' in h and 'Sun (10)' in h
    assert 'DE441' in h
    return list(csv.reader(io.StringIO(data.split('$$EOE', 1)[0].strip())))


def mean_flux(distances):
    return math.fsum(S / r**2 for r in distances) / len(distances)


def run(year):
    v, r = fetch(year, '1 d', 2), fetch(year, '1 d', 3)
    assert len(v) == len(r) == 366
    xyz = [math.hypot(*map(float, row[2:5])) for row in v]
    rg = [float(row[9]) for row in r]
    assert all(a[0] == b[0] for a, b in zip(v, r))
    assert max(abs(a-b) for a, b in zip(xyz, rg)) < 1e-13
    h = fetch(year, '6 h', 3)
    assert len(h) == 1461
    t = [float(row[0]) for row in h]
    assert all(b-a == 0.25 for a, b in zip(t, t[1:]))
    hd = [float(row[9]) for row in h]
    hf = [S/x**2 for x in hd]
    assert max(abs(a-b) for a, b in zip(rg, hd[::4])) < 1e-13
    july, = [d for d, row in zip(hd,h) if 'Jul-01 00:00' in row[1]]
    return mean_flux(xyz[:-1]), (math.fsum(hf[1:-1]) +
                                  0.5 * (hf[0]+hf[-1])) / 1460, july


if __name__ == '__main__':
    a, b = run(1700), run(2700)
    for year, row in zip((1700, 2700), (a, b)):
        print(year, *(f'{x:.12f}' for x in row))
    daily, six_hour, _ = [y-x for x, y in zip(a,b)]
    july_difference = S*((a[2]/b[2])**2-1)
    print(f'Daily annual mean change: {daily:+.12f} W/m²')
    print(f'Six-hour annual mean change: {six_hour:+.12f} W/m²')
    print(f'Six-hour annual change, July 1700 normalized: {six_hour*a[2]**2:+.12f} W/m²')
    print(f'July 1 only, July 1700 normalized: {july_difference:+.12f} W/m²')
    assert math.isclose(six_hour, -0.01504933784, abs_tol=1e-7)
    assert math.isclose(july_difference, 2.80183104319, abs_tol=1e-7)
