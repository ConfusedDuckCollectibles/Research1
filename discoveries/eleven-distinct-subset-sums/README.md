# Eleven distinct subset sums need a weight of at least 527

Pick eleven positive whole numbers. The sums of all 2,048 different
subsets must be different. How small can the largest number be?

The hypercube bandwidth bound said it must be at least 526. This
computer-assisted proof rules out 526. Some of the subset sums would
have to form consecutive runs, forcing two distinct subsets to have
exactly the same sum. A [known 594 construction](https://oeis.org/A276661)
still works, so the optimum remains in **[527, 594]**.

Malek's rounding theorem also gives 527 as a lower bound for real
weights whose subset sums differ by at least one. This settles the
eleven-weight case of Notik's Harper-plus-one conjecture, not the
general conjecture or the exact optimum.

## Verify

Read the [mathematical proof](PROOF.md) and replay the finite counts:

```sh
python3 check.py 11
```

The first replay uses Python's standard library. It regenerates
`certificate.json` and checks the implications using exact integer
constraint propagation and complete branching. The second computes
the hypercube neighborhoods using bitsets, and asks Z3 to find a
violating count profile; all three checks must be unsatisfiable:

```sh
python3 -m pip install z3-solver
python3 check_smt.py
```

The two implementations share the mathematical reduction, not
the neighborhood calculation or count-solver implementation. Neither
replaces review of the proof linking the counts to the collision.
This work is AI-assisted and not externally peer reviewed.
