# Nine real weights with separated subset sums: a lower bound of 153

Take nine positive real weights, and require every two of the 512 possible subset sums to differ by at least 1. How small can the largest weight be? This computer-assisted proof rules out a largest weight below **153**, raising the previous lower bound of [152](https://doi.org/10.5281/zenodo.24803361). There is still a known construction at **161**, reproduced by [check_upper.py](check_upper.py). **The exact answer remains open in [153, 161].**

The result uses the [full-range gap lemmas](../nine-real-full-gap-gates/) and an exhaustive search over the possible ranked subsets. Numerical linear programming was only used to find candidate proofs of impossibility. The public verifier rebuilds all necessary ranked profiles and checks every closure with integer or rational arithmetic. The transcript covers 45 exhaustive root cases and contains 180,282 explicit rational dual certificates. See [the proof and checker map](PROOF.md), [verification code](verify.py), and [attribution and license](LICENSE.txt).

## Replay

Use Python 3.11+ with NumPy and a Linux or macOS shell. No SciPy, optimization solver, network (after download), or solver cache is used by the verifier. The archive is split into ordered pieces; rejoin and unpack them first.

~~~sh
cat certificates/part-* > certificates.tar.xz
sha256sum -c archive.sha256
tar -xJf certificates.tar.xz
sha256sum -c transcripts.sha256
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python replay.py transcripts --require-all
python screen_duals.py transcripts
python check_upper.py
~~~

The replay must end with **CHECKED 45 of 45**. Structural regeneration is shared; replaying all 45 proofs may take several minutes. Python assertions must be enabled. The proof adapts Scott Schubr's prior work under CC BY 4.0. It is AI-assisted and not externally peer reviewed.
