# The genus-four maximum over F32 is 71

The [published table](https://manypoints.org/Details.aspx?g=4&q=32) leaves the maximum at 71–72. A curve with 71 points was known. This computer-assisted argument rules out 72, using a single linear system on the square of an elliptic curve. It has not been externally peer reviewed.

- [Proof and exact-search specification](THEOREM.md)
- [Replay](verify.sh): run `bash verify.sh` with Python 3 and a C++17 compiler. Standard libraries only. The replay rebuilds both scans over the quadratic extension and checks the base-field enumeration with both direct evaluation and a last-coordinate tally.
- [Known lower-bound witness](lower_witness.py): direct point recount of Howe's published Artin–Schreier curve.

Prepared with OpenAI assistance. The 71-point example and the previously published isogeny and double-cover reductions are credited to their original authors.
