"""Check author-source versions without importing their model or downloading the full archives."""
import argparse
import ast
import hashlib
import io
import math
import struct
import urllib.request
import zipfile
import zlib

RECORDS = {3: 22029651, 4: 25048736}
BASE = "Zenodo_repository/Core model and results/"
PLOT = BASE + "MCMC_readfiles/MCMC_readfile_JSedi.py"
MANTLE = BASE + "Model/Parametric_mantle.py"
CONFIG = BASE + "Model/Core_param_model.yaml"


def source_range(record, value, tag):
    url = (f"https://zenodo.org/records/{record}/files/Zenodo_repository.zip"
           f"?download=1&research1={tag}")
    request = urllib.request.Request(url, headers={"Range": value})
    with urllib.request.urlopen(request, timeout=30) as response:
        if response.status != 206 or "Content-Range" not in response.headers:
            raise RuntimeError("Server did not return a byte range")
        return response.read(262145)


def extract(head, tail, path):
    with zipfile.ZipFile(io.BytesIO(tail)) as z:
        item = z.getinfo(path)
        offset = item.header_offset - min(x.header_offset for x in z.infolist())
    assert head[offset:offset + 4] == b"PK\x03\x04"
    nl, el = struct.unpack_from("<HH", head, offset + 26)
    start = offset + 30 + nl + el
    compressed = head[start:start + item.compress_size]
    assert len(compressed) == item.compress_size
    assert item.compress_type == zipfile.ZIP_DEFLATED
    blob = zlib.decompress(compressed, -15)
    assert len(blob) == item.file_size and zlib.crc32(blob) == item.CRC
    return blob.decode("utf-8"), hashlib.sha256(blob).hexdigest()


def assignment(tree, name):
    return next(x.value for x in tree.body if isinstance(x, ast.Assign)
                and any(isinstance(t, ast.Name) and t.id == name for t in x.targets))


def inspect(plot):
    tree = ast.parse(plot)
    calc = assignment(tree, "likelihood_samples")
    published_panel = [(ast.literal_eval(k), ast.unparse(v))
                       for k, v in zip(calc.keys, calc.values)][2]
    label = next(x for x in ast.walk(tree) if isinstance(x, ast.Constant)
                 and isinstance(x.value, str) and "Average acceptance rate =" in x.value)
    textcall = next(x for x in ast.walk(tree) if isinstance(x, ast.Call)
                    and isinstance(x.func, ast.Attribute) and x.func.attr == "format"
                    and x.func.value is label)
    axis_source = next(x.iter for x in ast.walk(tree) if isinstance(x, ast.For)
                       and any(isinstance(c, ast.Call) and ast.unparse(c.func) == "ax.plot"
                               and any("acceptance_curve[" in ast.unparse(a) for a in c.args)
                               for c in ast.walk(x)))
    chainassign = next(x for x in tree.body if isinstance(x, ast.Assign)
                       and any(isinstance(t, ast.Tuple) and ast.unparse(t.elts[0]) == "combined_chains"
                               for t in x.targets))
    return published_panel, ast.unparse(textcall.args[0]), ast.unparse(axis_source), ast.unparse(chainassign.value.args[0])


def logical_check():
    def frac(t, sign):
        return 1 / (1 + math.exp(sign * 3 * (t - 1.7) / 0.7))
    print("time_Gyr  equation_32_fraction  released_code_fraction")
    for t in (0, 1.0, 1.7, 2.4, 4.5):
        print(f"{t:4.1f}      {frac(t,1):.9f}            {frac(t,-1):.9f}")
    assert frac(0, 1) > 0.999 and frac(4.5, 1) < .00034
    assert frac(0, -1) < .001 and frac(4.5, -1) > .99966


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cached", nargs=4, metavar=("V3_HEAD", "V3_TAIL", "V4_HEAD", "V4_TAIL"))
    args = ap.parse_args()
    results = []
    for j, (version, record) in enumerate(RECORDS.items()):
        if args.cached:
            with open(args.cached[2*j], "rb") as a, open(args.cached[2*j+1], "rb") as b:
                head, tail = a.read(), b.read()
        else:
            head = source_range(record, "bytes=0-262143", "figure7-head")
            tail = source_range(record, "bytes=-131072", "figure7-tail")
        plot, plot_hash = extract(head, tail, PLOT)
        mantle, _ = extract(head, tail, MANTLE)
        config, config_hash = extract(head, tail, CONFIG)
        result = inspect(plot)
        assert "np.exp(-self.klog*(t-self.t_transi))" in mantle
        print("Archive v", version, result, plot_hash, config_hash)
        results.append(result)
        if version == 4:
            assert "\ns\n" in config and "entropy_buget_bool : Trues" in config
            try:
                import yaml
            except ImportError:
                pass
            else:
                try:
                    yaml.safe_load(config)
                except yaml.YAMLError:
                    print("v4 config: YAML parse error reproduced")
                else:
                    raise AssertionError("Expected v4 YAML to be invalid")
    assert results[0] == (("Mantle cooling rate", "combined_chains['dTpdt_2Gyr']"), "acceptance_avg", "range(N)", "N * 2")
    assert results[1] == (("Surface heat flow", "qs_chains['Qs_tot']"), "acceptance_avg_qs", "range(N)", "N")
    logical_check()


if __name__ == "__main__":
    main()
