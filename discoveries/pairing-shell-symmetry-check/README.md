# When the strongest pairing shell picks the wrong gap symmetry

A shortcut in a superconducting gap calculation can pick the wrong symmetry even when the strongest interaction shell is unchanged and **both shells favor the same symmetry in isolation**. The missing ingredient is how the bands couple the two shells.

This is a scope check on the single-band, static framework in [Profe, Gingras and Valentí, arXiv:2612.15130v1](https://arxiv.org/html/2612.15130v1), especially Eq. (35), §III.2 and §IV. The full block equation is not in dispute. The authors already note that distance and symmetry can be intertwined. The examples below show why keeping the dominant shell fixed, or even checking each shell separately, does not make the shortcut exact.

## Exact example

Use a square lattice and the real, orthonormal form factors `cos(j kx) ± cos(j ky)` for `j=1,2`. The plus sign is extended s-wave (A1); the minus sign is d-wave (B1). The shells are axial bonds of lengths one and two. The singlet attraction is diagonal in these shells with the same entries in either symmetry: `g1=1`, `g2=g<1`. Set other singlet shells to zero. This shell interaction is of the stated momentum-transfer form: in Eqs. (5), (7) and (8), take `D=0` and choose the Fourier coefficients of `C` to be `−gj` at the four axial vectors of length `j`, zero elsewhere. The corresponding triplet interaction is repulsive on these shells.

Take the following fixed, square-symmetric propagator weight, with `c_mx=cos(m kx)` and `c_my=cos(m ky)`:

```text
χ(k) = 7 + (c_1x c_1y + c_2x c_2y)/5
         + (3/2)(c_1x + c_1y − c_1x c_2y − c_2x c_1y).
```

It is positive everywhere, since `χ ≥ 7 − 2/5 − 6 = 0.6`. Fourier orthogonality gives the following shell-overlap matrices:

```text
               [7.1  0.0]               [6.9  1.5]
A1 overlap =  [0.0  7.1]  B1 overlap =  [1.5  6.9]
```

Each isolated shell ranks A1 above B1. With both shells present, the spectrum is that of `sqrt(G) L sqrt(G)` in each symmetry block, with `G=diag(1,g)` and `L` the corresponding overlap matrix. The largest A1 eigenvalue is **7.1** for every `g<1`. In B1, the determinant of `7.1 I − sqrt(G) L sqrt(G)` is `(142 − 363g)/100`, and its first diagonal entry is positive. Thus **A1 wins below `g=142/363`; B1 wins above it**. The length-one attraction remains stronger on both sides. Turning off the off-diagonal overlaps removes the reversal.

## Check with a metallic band

The same behavior occurs with a regular band crossing the Fermi level, not only a constructed weight. For nearest-neighbor hopping one, take the dispersion
`ξ = −2(c_1x+c_1y) − 0.4 c_1x c_1y − 0.8(c_2x+c_2y) − 1.75`
at `T=0.15`, and use `χ=tanh(ξ/(2T))/(2ξ)` with its continuous limit at zero. The propagator and the strongest interaction shell are held fixed.

| Weaker attraction `g` | A1 leading eigenvalue | B1 leading eigenvalue | Leading symmetry |
| ---: | ---: | ---: | --- |
| 0.15 | 0.493467 | 0.427388 | A1 |
| 0.90 | 0.604164 | 0.697283 | B1 |

The A1 diagonal overlaps are about 0.490029 and 0.589966, both larger than their B1 counterparts of 0.399373 and 0.559432. The reversal comes from cross-shell mixing, not a change in which isolated shell wins.

**What this does not show:** These are static, phenomenological pairing inputs, not a microscopic calculation for a named material or a reproduction of the paper’s Hubbard phase diagram. A largest eigenvalue ranks channels at the stated temperature; it does not establish a transition temperature. This result does not identify the microscopic cause of any measured gap.

**Replay:** Run `python3 check.py`. It uses rational Laurent-polynomial arithmetic and an independent momentum grid for the first example, and refines the grid for the metallic example. No external dependencies. Not peer reviewed; prepared with AI assistance.
