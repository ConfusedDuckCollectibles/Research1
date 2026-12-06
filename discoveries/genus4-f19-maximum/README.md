# Forty-eight is the exact ceiling: genus 4 over F₁₉

How many points can one of these algebraic curves have, if the only numbers allowed are the 19 remainders modulo 19? The published table gives a range of 48 to 50. Everett Howe already found a curve with 48. This argument rules out both 49 and 50.

The proof uses the arithmetic constraints on a curve's Jacobian to reduce any hypothetical counterexample to a short list, then proves that remaining candidates must double-cover much smaller curves. Exact enumerations rule out those covers. The replay includes two implementations of the cover counts and two checks of the finite Hermitian form certificates.

- [Proof and computational scope](THEOREM.md)
- [Replay entry point](replay.sh): Python 3 with NumPy 2.3.5 and SymPy 1.14.0 (tested versions), Node.js and a C++17 compiler
- [Previous bounds in manYPoints](https://manypoints.org/Details.aspx?g=4&q=19)

Status: AI-assisted, computationally cross-checked, not externally peer reviewed. This settles one entry in the finite-field curve table, not the general maximum-point problem or the Riemann hypothesis.
