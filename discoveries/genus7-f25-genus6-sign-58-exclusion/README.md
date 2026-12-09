# The 58-point genus-six sign cover in type A

This package treats one branch of the search for an 86-point genus-seven curve over the 25-element field. A hypothetical curve in this branch would be a cubic cover of the maximal elliptic curve $y^2=x^3+1$, with one rational total branch, and its Galois closure has a quadratic subcover of genus six. The complete exact check excludes **58 rational points** for that quadratic subcover. In type A only 52 and 55 remain as possible counts for the genus-six sign cover. The unrestricted 84–86 point bound does not change. It is not a nonexistence result for arbitrary genus-six curves with 58 points or a bound on all genus-seven cases. For context, see the [61-point companion calculation](../genus7-f25-genus6-sign-61-exclusion/) and the [84-point construction indexed by manYPoints](https://manypoints.org/Details.aspx?g=7&q=25).

## How the check works

1. Enumerate the possible smooth quadratic covers by their rational split, inert and ramified fibres. A 36-point base and ten geometric branch points leave six possible rational branch counts: 0, 2, 4, 6, 8 or 10.
2. For branch counts 0, 2, 4 and 6, compute the allowed early point counts and closed-place signatures using exact integer arithmetic. For the two higher branch counts the replay checks every smooth canonical section.
3. For each remaining section, try each rational split place as the proposed total branch of the cubic. Reciprocity gives necessary equations for the two nonzero ternary residues required by the rational point count. Two deterministic interpolation orders, a direct sparse-support check and a separate residue-mask implementation check the feasibility constraints. The last two do not just compare output counts from swapping an input seed.

The [proof guide](PROOF-GUIDE.md) states the normalization, exact filters and obstruction. The [earlier reciprocity reduction](../genus7-f25-genus6-sign-67-exclusion/) supplies the type-A setup. This is a computer-assisted result, not externally peer reviewed. The research and replay code were developed with AI assistance.

## Verified coverage

| Rational branch places | Canonical sections checked | Proposed total places per method | Survivors |
|---:|---:|---:|---:|
| 0 | 2,041,519 | 59,204,051 | 0 |
| 2 | 1,332,084 | 37,298,352 | 0 |
| 4 | 119,448 | 3,225,096 | 0 |
| 6 | 3,520 | 91,520 | 0 |
| 8 | 1,118 | 27,950 | 0 |
| 10 | 158 | 3,792 | 0 |

All four scans rejected all **99,850,761 proposed total places** per method. Each row counts canonical sections within the verified task partition; representations from different branches are not pooled. See [coverage and output hashes](results.txt). The two low-branch geometry enumerators agreed in both field presentations, including multiplicities, and the two low-branch piece audits independently checked the recorded four-method outputs across 176 shards. The arithmetic signatures agree with a separately implemented full-interval enumerator.

## Run it

From this directory, run `bash replay.sh smoke` for the bounded low-branch smoke test, or `bash replay.sh full` for the complete exact calculation. The replay needs Python 3.11+, a C++20 compiler with OpenMP, Bash, gzip, and flock. `GEOMETRY_THREADS` and `RAY_THREADS` set parallelism. The full replay uses several gigabytes and can take substantial time; restart it in the same directory to reuse checkpoints. To independently regenerate and compare the arithmetic signature tables as part of the full replay, set `VERIFY_REFERENCE=1`.
