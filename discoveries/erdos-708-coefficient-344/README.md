# A coefficient-3.44 bound for Erdős Problem #708

Let A be a set of n distinct integers at least 2. Write M for its largest
member. From any block of M consecutive integers, select as few numbers
as possible whose product is divisible by the product of all members of
A. The worst-case minimum, over A and over the block, is called g(n).

This note gives a computer-assisted refinement of [Hanul Lee's coefficient-3.46
preprint](https://aixiv.online/abs/2612.02211). At c=86/25, the proof
framework gives the inequality

  g(n) ≤ min { L ≥ 1 : L − π(L) ≥ floor(86n/25) }
       ≤ floor(86n/25) + π(2 floor(86n/25)),

where π counts primes. In particular, its leading coefficient is 3.44.
It does **not** settle the [original conjecture](https://www.erdosproblems.com/708),
which asks for coefficient 2.

## What changes

This extends, and critically depends on, Lee's analytic hinge/comparison
framework. The three refinements are a four-mark estimate for sources
with six active prime powers, a uniform prime-count envelope in the
short-prime-power moment bounds, and a piecewise rational bound on
the overlap of the two prefix profiles. See FOUR-MARKS.md,
PREFIX-REFINEMENTS.md, and PARAMETER-CLOSURE.md. No integer length cutoff
extension or argument for coefficient 2 is used here.

The chosen finite certificate covers all 100 base intervals (with
rational subdivisions in hard cases). The exact integrated reserve is
1389/320000. The exact outgoing charge is recorded in
c344-mixed-proof.json. It is strictly smaller than the reserve; the
separate arithmetic audit checks the positive margin without rounding. Floating point ranks candidate witnesses but
does not decide their strict certificate inequalities.

## Replay and scope

Download [Lee's v1 source](https://aixiv.online/src/2612.02211v1) to a
new directory as the file source. Its expected SHA-256 is
6c5e3bce7882b54bf1a5ed05725342f4dd9c552c6c69a0a39a633716f3ab26ea,
the hash from the public priority record. Unpack it into ./upstream
without editing its files. Run bash verify_release.sh from the directory
containing the package and archive, using CPython 3.12. A clean replay for each selected case is independent of the
original result files and can be done in separate jobs. This
is a CPU computation with multiple nontrivial stages; output is
checkpointed by interval. Do not skip failed stages or turn off Python
assertions. The independent arithmetic-only totals check is
python audit_recipe.py c344-mixed-proof.json; it is not a full proof replay.

The cell indexed 55 uses four quarter-cells with the same exact
branch and other constant bounds; this route was checked in separate
processes before replaying it sequentially.

The original source is not included. This is a computer-assisted
Research1 result, prepared with AI assistance and not peer reviewed.
The latest public [aiXiv ledger](https://aixiv.online/problems/erdos-708)
listed 3.46 as the best result indexed at the time of this check;
we make no claim about unpublished work.
