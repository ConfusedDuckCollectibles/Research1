# Reproducing the finite computations


## Layout and tools

Each new size has a `PROOF.md` inside `size68`, `size102`, `size136` or `size153`. The 34-, 170- and 204-point modules are linked at an immutable commit in the [umbrella proof](PROOF.md). Run each command from its module directory unless stated otherwise. Use Node 20+, a modern C++ compiler (C++20 suffices for the bundled sources), and Python 3. The bundled numbers and arrays are hand definitions or exact computed outputs, not floating-point outputs. Run `sha256sum -c SHA256SUMS` from this directory to verify packaged bytes. The transcripts identify the author runs and separate independent replays; a recorded author run is not automatically an independent rerun.

## 68: complete four-branch packet

**Common prerequisites:** STRUCTURE with weighted K12 and planar atlas; Boolean K11 exclusion for all cap≤12; exact cap-four planar directions. The actual-rich proof requires ROOT-K10-LOW/SEXTIC, outputs and grid data, MARKED12 and reciprocal rejection of type B, then ONE-RICH-MOMENT-GATE and ONE-RICH-EIGHTH/ONE-RICH-HEAVY for the opposite mate's full M8. Those are real hypotheses, not illustrative side scans. Type A gives cap nine only within the marked pencil.

1. **Both caps ≤11, both high:** K10-REDUCTION, CYCLE-TOMOGRAPHY and ISOLATED-COPIES handle the actual chart and marks; BOTH11, MIXED11-10, BOTH10 handle the exhaustive physical maxima. Retain BOTH10-GEOMETRY-FIXTURES and COVER. Source/target coverage, not just row-rank counts, is load-bearing.
2. **Exactly one high:** ONE-HIGH and ONE-HIGH-Q15-M9 give the high mate's moments through nine; GRAM gives the filtered algebra, split fibre and irreducible cubic. Use the bundled NEITHER-RICH-ONE-HIGH-JET-CLOSURE.md, which finishes with an actual four-point line. Include JET-INDEPENDENT and its transcript because they directly certify physical four-line counts. INTEGRAL, NORMAL, RECIPROCAL8 and the unused one-rich cubic-height drivers are not required for this route.
3. **Both globally cap≤9:** NEITHER-RICH-BOTH-LOW, its parity/energy replay, inherited M7/low-pencil M8 finite gate and WEIGHTED-K11-CAP9. The optional cap5 profile/late weighted K10 pilot is not used in the contradiction.
4. **Actual 12-plane:** ACTUAL12-NINTH-GRAM plus both new replays. Use the full 17-orbit NEITHER-RICH-K10-ATLAS output: the checker tests all 45 grids, the unique reciprocal grid14/copy1 for opposite cap ≥11, and five signed patches. The earlier both-12 theorem is no longer needed as an implication.

Run NEITHER-RICH-K10-ATLAS.cjs with no arguments for all [0,17). Once its compared expected output is present:

    node ACTUAL12-NINTH-ENERGY.cjs
    node ACTUAL12-NINTH-RECIPROCAL.cjs NEITHER-RICH-K10-ATLAS-EXPECTED.jsonl
    node NEITHER-RICH-BOTH-LOW.cjs
    node NEITHER-RICH-BOTH10-COVER.cjs

Run BOTH10 atlas/geometry/height and MIXED11-10 atlas before COVER; see its input order. The capped rich ROOT-K10-SEXTIC.cpp runs all six sectors by default or accepts sector 0–5. Compare its counters and nine literal arrays. K10-MODELS-INDEPENDENT.js accepts ROOT-K10-MODELS.json and MARKED12-INDEPENDENT-EXPECTED.json. Reproduce Q15-M9 over its complete scope, not an earlier prefix.

**Audit precision:** simultaneous-high audit reports fresh full decisive author transcripts and separate reconstruction of census, marks, cycles and representative algebra, not a separate implementation of every signed-patch expansion. Q15-M9 has a complete independent 704-case replay; Jet and weighted cap9 K11 have separate exact checkers. The [size-68 independent audit](size68/SIZE68-INDEPENDENT-AUDIT.md) verifies both-low and actual-12, including a separate variance enumeration, reciprocal replay, cap-12 catalogue cross-check and Gram verifier. The old one-rich M8 source files are load-bearing; do not describe an independent full rewrite of that search absent evidence.

## 102: actual-K10 marks and genuinely weighted final

SIZE102-CLOSURE requires STRUCTURE, SIX-LINE, MOMENT10, FIVE-LINE-AND-RICH13, RICH13-RECIPROCITY, WEIGHTED-K12, K11-ATLAS and K11-WEIGHTED with their replays. The weighted seven-bad-profile join is essential; Boolean K11 alone does not prove the implication. Run K11-ATLAS in its documented Boolean/lower-degree modes and quintic ORBIT START END in all ten [0,4913) ranges with K11-WEIGHTED-SHARDS; run the marked reciprocity verifier on matching regenerated files.

Run K10-MARKED-ATLAS quartic and all quintic ORBIT START END ranges: orbit 0 [0,51), orbit 1 [0,51), orbit 2 [0,170). Compare all 18 witnesses and run K10-MARKED-GEOMETRY; run node K10-CAP10.cjs all for every weighted orbit. Include the independent cap10 4+4-join and expected outcomes if claiming independent computational coverage. The final audit passes proof and gauges but independently reran only six positive cap12 shards and selected older atlases. The author full expected coverage is the proof-bearing run; do not market independent samples as a full independent rerun. A separate clean full run of the cap12 and older weighted K11 shards is a release-quality check.

## 136: cross-size dependencies

STRUCTURE, FOUR-LINE, K11-PROOF, K10-PROOF and reciprocal supporting arguments are essential. Run the 14 staged families listed in the independent audit and the complete K11/K10 drivers. Most verify-* files are Function bodies rather than top-level executables; use the documented Function runner and exact arguments. Do not use the old HIGH-K-PREFLIGHT truncated atlas as evidence.

Size136 drivers consume size153 five-special-lift-chart.cjs, six-special-lift-chart.cjs and MIXED-SECTION-EXPECTED.jsonl. The prose also consumes lifted five-/six-special outputs and the size153 cap-three/TT incidence machinery. The three required inputs are copied byte-for-byte from `size153` into `size136` so that the supplied drivers run with their original filenames. Verify the copies with `cmp` if desired. The independent audit passes and reports matching staged gates and a distinct high-axis join; verify the cross-size paths under the final release layout.

## 153: integrated proof and exact incidence census

Include INTEGRATED-PROOF, FULL-NORMAL, FULL-LAYER-SHADOW-TYPES, BOTH-NO-FULL, NO-FULL-PILOT, MIXED-CLOSURE, MIXED-SECTION-ATLAS, BOTH-FULL-RESIDUAL, BOTH-FULL-TT and SIX-SPECIAL-SHADOW. Reproduce the weighted non-full catalogue, Wang/Triangle chart rejection, both cap16 and lifted cap17 cubic/quartic profiles, cap3 and mixed rich incidences, Hesse gate, and full multiaxis chart. Regenerate FIVE-SPECIAL-EXPECTED.json with five-special.cjs before running both-no-full.cjs. Match the earlier pinned public verify-170-atlas source wherever the full-normal proof borrows it. Published labels and lifted vs no-lift data must not be interchanged.

For the final T/T branch pin [nauty 2.9.3 source](https://pallini.di.uniroma1.it/nauty2_9_3.tar.gz), SHA-256 9fc4edae04f88a0f5883985be3b39cf7f898fd6cc96e96b9ee25452743cc1b5b, and build standard genbg. For each r=7,…,13 run genbg -c -Z1 -d3 -D3 r r > r.g6. Run python3 tt-g6-rank.py 7.g6 8.g6 9.g6 10.g6 11.g6 12.g6 13.g6. Expected counts 1,1,3,10,31,229,2036 and max F17 nullities 0,0,2,1,2,2,2. No need to bundle the upstream tarball or stored graph6 archive. The integrated analysis and all three scoped independent audits pass.

## Verification scope

The enclosing mathematical arguments are not formally verified or externally peer reviewed. Exact arithmetic replays verify the finite statements they are designed to check. The four new modules bundle the proof-bearing sources and expected outputs, plus selected independent checks; the descriptions above distinguish complete replays from partial ones. Third-party source is linked rather than redistributed.
