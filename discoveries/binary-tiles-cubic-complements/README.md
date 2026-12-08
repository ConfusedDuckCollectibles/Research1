# Two exact tests for 32-point binary tilings

**Extension:** [Classifying all cubic graph complements through binary degree 19](higher-degrees/), and an analytic classification of four-point projections in every odd degree.

1. **The cubic graph over F₃₂ has exactly 2,048 tiling complements. All are affine subspaces.** The classification uses an analytic theorem for graph-shaped complements over every odd-degree binary field, plus an exact small check for projections of intermediate size over F₃₂.
2. **There is a tiling of F₂¹⁰ by two full-rank, aperiodic 32-point sets with no common tiling complement.** Even a common packing of their translates uses at most **16** positions. Both sets separately have linear complements and are spectral. Each meets every affine four-flat in at most nine points.

These results test possible proof strategies for the 32-point case. Neither settles the general tile-to-spectral implication. This work has not been externally peer reviewed.

## 1. The cubic graph

Let K=F_(2ⁿ), with n odd and n≥3, let Tr be the absolute trace to F₂, and let A={(x,x³): x∈K}. For t≠0, the second coordinates of differences of A with first coordinate t are precisely

    {s : Tr(s/t³)=1}.

Indeed the difference is t³(1+u+u²), and u+u² has image the trace-zero hyperplane. Thus a graph of g:K→K is a tiling complement exactly when

    Tr((g(x+t)+g(x))/t³)=0   for every x and every t≠0.   (1)

### Graph-complement theorem for odd n

The solutions to (1) are exactly g(x)=a x + a^(2^(n−1)) x² + b, with a,b∈K.

For an additive g, write its unique linearized polynomial ∑ a_i x^(2ⁱ), i=0,…,n−1. Uniqueness follows from the polynomial degree bound, and the number of such polynomials matches the number of binary-linear maps. Exponents of the trace polynomial Tr(g(t)/t³) are read modulo 2ⁿ−1 on K*. The exponents for i=0,1 are −2,−1, in the same doubling orbit. For i≥2 the exponents 2ⁱ−3 have mutually distinct binary weights i−1, smaller than the weight n−1 of −1, and each has full doubling orbit of size n. To see the latter, cyclic binary shifts of each exponent's n-bit word can only have a proper period if it consists of repeated blocks. These words have one or two circular runs of ones, and odd n excludes a twofold repetition. The same full-orbit argument applies to −1. Hence the nonoverlapping exponent coefficients vanish exactly when a_i=0 for i≥2 and a_1=a_0^(2^(n−1)), using Tr(a_0 t⁻²)=Tr(a_0^(2^(n−1)) t⁻¹). No additive g has this trace polynomial constantly one: its reduced polynomial has no constant term, and degree at most 2ⁿ−2 on the 2ⁿ−1 nonzero inputs.

Suppose a solution has Boolean algebraic degree exactly two; its polarization B(x,t)=g(x+t)+g(x)+g(t)+g(0) is alternating bilinear. Subtracting (1) at x=0 gives Tr(B(x,t)/t³)=0. By the additive calculation, B(x,t)=a(x)t+a(x)^(2^(n−1))t² with a binary-linear a(x). The identity B(t,t)=0 forces a(t) to be either 0 or t². For nonzero a(t), use (2^(n−1)−1)·(−2)≡1 mod 2ⁿ−1. A linear map with each t mapping to 0 or t² is identically zero or the squaring map: the two nontrivial choices on nonzero inputs cannot coexist by applying linearity to their sum. In the second case B is the polarization of x³, so g differs from x³ by an affine map. Then (1) at x=0 requires an additive map with trace polynomial constantly one, already excluded. In the first case g is affine. There is therefore no degree-two solution. Solutions are closed under translation and binary addition, hence under finite differences. A maximal-degree monomial of degree d≥2 in a coordinate of g yields a degree-two solution after taking d−2 coordinate differences along variables of that monomial, a contradiction. This proves the theorem. The displayed affine maps indeed satisfy (1).

### All complements over F₃₂

Translate a complement T to contain (0,0). Let X be its projection to the first coordinate and let k=|X|. For each x∈X, its second-coordinate fiber is contained in a coset of the annihilator of the span of {(x+y)⁻³ : y∈X, y≠x}, using the trace pairing. Each other occupied fiber supplies one constraint, and the k−1 normals are distinct because cubing permutes K*. Hence the normal span has dimension at least ceil(log₂ k), and every fiber has at most 2^(5−ceil(log₂ k)) elements. To reach 32 points, k has to be a power of two, every span must have dimension log₂ k, and every fiber must attain its bound.

At x=0 the reciprocally cubed projection including zero must itself be a subspace. The replay lists all such subspaces (1,31,155,155,31,1 by dimension) and checks their inverse images at every occupied x. Dimensions 2,3,4 leave no candidates. The independent replay checks the same result using distinct enumeration and finite-field multiplication methods, and prints scale-orbit witnesses.

- k=1 yields the vertical subspace.
- k=2 gives X={0,t}, t≠0. In both fibers the second coordinates form the same trace-annihilator of t⁻³, because T contains the origin. This gives 31 subspaces.
- k=32 gives 32 graph subspaces through the origin by the theorem (b=0).

These are 64 linear subspaces. Each has 32 distinct translates, yielding 2,048 affine complements in total. The replays also verify the rank of A, its difference set, every proposed subgroup complement by literal addition, and the rank of the full 160-variable binary graph-constraint matrix (150). The cubic function's derivative property is standard for Gold functions; the statement here classifies its actual tiling complements rather than claiming the derivative fact as new.

## 2. A full-rank pair with no common complement

The decimal coordinates are bit encodings of F₂¹⁰ vectors, with XOR as addition. The files E.txt and T.txt give the two factors. A literal count checks all 1,024 sums occur once, and the Python replay checks affine rank ten, aperiodicity, and maximal four-flat occupancy nine for each factor. Any four-flat attaining nine intersections contains five affinely independent points, so testing the spans of all such subsets suffices. The subgroup complements checked in the Python replay give spectra by taking their binary orthogonal complements, also verified directly by character sums.

For a common packing of copies of E and, separately, copies of T, any two selected translation positions must differ by a vector outside (E+E)∪(T+T). Translate the packing to include 0, leaving 466 admissible nonzero vertices. Join vertices precisely when their difference is allowed. The remaining positions form a clique. Two exact algorithms certify that no clique of size 16 is possible on the 466 nonzero vertices (that would give 17 including 0). A 16-position witness including 0 is the subspace generated by 4,16,138,320. The maximum is thus 16, ruling out a single 32-point complement that works for both factors even if that complement need not be linear. This does not rule out different complements or spectra for E and T. It rules out a simultaneous-complement shortcut without relying on lower affine rank, periodicity, or a dense four-flat.

## Reproduce

Run `sh reproduce.sh` using Python 3 and GCC (C++20). All checks are exact; no solver tolerances, Internet downloads, or third-party datasets are needed. For context on the dimension-ten problem, see [Ferguson and Iosevich, §5](https://arxiv.org/html/2610.30712) and [Kadowaki](https://arxiv.org/abs/2610.24022). We do not make a priority claim about simultaneous-complement obstructions in smaller or other groups.
