# Nine real weights with distinct subset sums: bound of 154

Take nine positive real weights. There are 512 ways to select some of them, including selecting none. Require any two totals to differ by at least one. How small can the largest weight be?

**This computer-assisted result rules out a largest weight below 154.** A known nine-weight integer construction has largest weight 161, so the real optimum lies in **[154, 161]**. This improves our earlier [153 bound](../nine-real-subset-sums-153/), which strengthened [Scott Schubr’s published bound of 152](https://doi.org/10.5281/zenodo.24803361). It does not decide the real optimum or improve the integer optimum. It has not been externally peer reviewed.

## Why the check covers every candidate

The [proof map](PROOF-MAP.md) links the prior analytical reductions and explains the remaining exact casework. [Additional Harper cuts](MORE-CUTS.md) give rank restrictions for 31 more initial segments of the ordered totals. The checker independently derives those cuts and regenerates all the remaining compatible rank profiles. It covers all 201 root states without trusting a producer-supplied roster. Each linear-programming closure is checked by exact nonnegative rational arithmetic; a numerical solver is not needed for replay.

## Reproduce

From this directory on Linux, use Python 3.10+ with NumPy, a C++17 compiler, and standard archive/checksum tools:

```sh
cat certificates/part-* > certificates.tar.xz
sha256sum -c archive.sha256
tar -xJf certificates.tar.xz
sha256sum -c transcripts.sha256
c++ -O3 -std=c++17 compatible.cc -o compatible
OPENBLAS_NUM_THREADS=1 python replay.py --integer
python check_upper.py
```

For a faster exact run, also compile `c++ -O3 -std=c++17 -shared -fPIC rank154_native.cc -o rank154_native.so` and pass `--native-kernel` to `replay.py`. Both modes check the same arithmetic claims. Do not use Python’s `-O` flag. A full successful replay ends with `CHECKED 201 of 201`. See the [record of exact replay](exact-replay-summary.txt) for shard checksums and counts.

This is AI-assisted independent research built on Schubr’s work; see the [upstream attribution](LICENSE.txt) and proof-map references.
