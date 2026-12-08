# The maximum for genus four over F₂₉ is 67

**Computer-assisted result, not externally peer reviewed.** A genus-four curve over the 29-element field can have 67 rational points, but cannot have 68. Howe's published range and the manYPoints entry were 67–68; the example with 67 is Howe's.

The remaining case is not ruled out by a numerical point-count bound alone. Six zeta-function candidates survive that first check. Three fail because their algebraic pieces cannot be joined into a Jacobian. Two force a double cover of a lower-genus curve, and the last forces a genus-two quotient by a different argument involving Hermitian forms. An exact search excludes all these covers.

- [Proof and search coverage](PROOF.md)
- [Howe's bounds, table and construction](https://arxiv.org/abs/1108.5393)
- [manYPoints entry](https://manypoints.org/Details.aspx?g=4&q=29)

To replay with Python 3, SymPy and a C++17 compiler:

```sh
bash replay.sh
```

No downloaded datasets or paid software are used. The replay independently recounts the 67-point example and checks every supplied Hermitian certificate using integer arithmetic. The genus-two cover checker also reruns with a second choice of anchor, binomial local expansions, and reversed elimination order.
