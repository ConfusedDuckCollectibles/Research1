# No 178-point candidate with a genus-two involution quotient

A genus-four curve over F101 with 178 rational points cannot admit an F101-rational involution whose quotient has genus two. This removes 18 of the 37 polarization classes that survived the [first symmetry test](../README.md). Nineteen remain: six with no nonidentity rational curve automorphism and thirteen whose only possible nonidentity rational automorphism is an involution with elliptic quotient. The global bound is still **176–178 points**.

The finite calculation also gives an exact restricted maximum: a genus-four double cover of one of the genus-two curves in the pure trace −19 isogeny type has at most **174** points, and an explicit cover below attains 174. This does not replace the previous 176-point construction with a different quotient type.

## 1. Base curves and the covering search space

The previous reduction leaves only a Jacobian isogenous to E^4, where E is an ordinary elliptic curve of trace −19. A genus-two quotient of a hypothetical curve therefore has Jacobian isogenous to E². The polynomial of Frobenius and its square give 140 points over F101 and 9884 over F101². Its 2-torsion action is order three with no fixed vectors, so the six hyperelliptic branch points split into two degree-three orbits. The [previous finite enumeration](../README.md#2-a-finite-list-of-elliptic-covers-from-the-genus-two-quotients) gives nine explicit models with these data, allowing repetitions. Conversely the two point counts of these genus-two models determine their Weil polynomials and give the pure type E².

Choose a hyperelliptic coordinate in which one rational, unramified fiber lies above infinity, and scale so the sextic F(x) in y²=F(x) is monic. Denote its two rational points at infinity by P0 and P1. None of the models has any rational or quadratic-field Weierstrass point, since both branch orbits have length three.

A separable double cover with genus four is branched in a reduced effective divisor B of degree two by Riemann–Hurwitz. Over F101 such a cover is specified by a degree-one line bundle L with L²≅O(B), a defining section, and a square class of field constants. The Jacobian has odd order 121², so for each B its rational square root L is unique (identify each degree of the Picard group using P0, then multiply by 2). Over a finite field these rational Picard classes have rational line bundle representatives.

By Riemann–Roch, the degree-two class L+P0 has an effective representative D. It is unique unless this class is canonical. The canonical class is P0+P1, and gives L=P1. Then 2L is 2P1 and has only that effective representative, because P1 is not a Weierstrass point. This divisor is not reduced, so no possible cover is lost by omitting all canonical D. All remaining D consist of two rational points (allowing repetitions but excluding hyperelliptic fibers) or one closed point of degree two not forming a fiber. These are enumerated explicitly, with P0 and P1 included. On each model we find 14,640 such D, exactly 121²−1.

For each D, enumerate projective sections of the divisor 2D−2P0. Its dimension is one, except for the unique L with 2L canonical, where the dimension is two. For that pencil we include all 102 projective lines. A projective section gives a function h with (h)+2D−2P0 effective of degree two, and the cover is z²=h or its nonsquare twist. This includes 139 sections giving a double rational point. These contribute the constant square classes: when the effective divisor is 2P, odd Jacobian order forces L=P and h to be a constant times a square. The omitted canonical D accounts for the only other double-point divisor. All 14,602 reduced effective degree-two divisors are thus included, agreeing with (140²+9884)/2−140.

## 2. Exact linear algebra and local counts

Write D=D_f+m0P0+m1P1, where finite D_f has degree d. The x-coordinate polynomial u is monic of degree d. A polynomial v of degree below d records the y coordinate modulo u; for repeated points use the first derivative of y, and for a degree-two closed point use linear interpolation in F101². Lift v uniquely modulo u² to a square root W of F there (the derivative 2v is invertible modulo u). A function in the needed section space can be written

    h = (A(x)+B(x)y) / u(x)^2.

Indeed multiplying by u² clears all finite poles even before imposing the condition at the hyperelliptic conjugates. Regularity on the affine sextic gives a numerator of this form. The cancellation conditions at the conjugate finite points are exactly A−BW≡0 modulo u². These also apply to repeated points by the lift modulo u².

At the two infinities bound the numerator pole orders by 2d+2m0−2 and 2d+2m1, respectively. Their maximum M gives deg A≤M and deg B≤M−3 by taking the sum and difference under y↦−y. Impose the sharper bound at each infinity by using the formal series for ±sqrt(X⁶F(1/X)) at X=1/x. Every constraint is linear over F101. A row reduction finds the complete section space.

At a rational point Q of the base, even order of h contributes 1+chi(c) points, where c is its leading local coefficient; odd order contributes one. The denominator is a square, so it can be ignored for the parity and square class calculation. We implement two local routines: one takes Taylor or Laurent coefficients directly; the other strips any common A,B zero and uses the polynomial norm A²−F B² divided by the nonvanishing conjugate factor. They agree at the level of every computed total. A nonsquare twist negates the sum of characters, so both twists are checked by the absolute score. Selecting a different rational infinity fiber produces the same result on every model.

Across each base model, the largest score of the branched covers is 34, so the largest point count is 140+34=174. For example, take

    F(x) = (x³+x+1)(x³+3x²+5x+33)
    z²   = 15+48x+63x²+41x³−x⁴+(x+8)y.

The branch points are (2,84) and (20,45) on y²=F(x); the resulting normalized curve has 174 points. [witness.py](witness.py) checks the branch orders and point count directly from the factored norm, without the covering search.

## 3. Which polarization cases remain?

Among the 37 surviving classes in the [Schiemann catalogue](https://www.math.uni-sb.de/ag/schulze/Hermitian-lattices/D-43/dim4), 31 have polarized group order four. For a nonhyperelliptic curve, its sole nontrivial rational curve automorphism in this case would be one of a pair ±U. We enumerate all lattice isometries for these 31 forms by matching norms and pairings on an O-basis. [involutions.py](involutions.py) uses the integral trace Gram matrix and completes squares by exact rational linear algebra to enumerate vectors of the required norms; pairings against v and against wv, where w=(1+sqrt(−43))/2, recover the full Hermitian pairing. The found group order is checked against the published order. The noncentral pair consists of actual involutions in all 31 cases.

For 18 pairs, both Hermitian traces are zero, so either Torelli sign has a two-dimensional invariant space and gives a genus-two quotient. This is now impossible. For the other 13 the traces are ±2, hence the possible quotient is genus one (the other sign would give genus three, impossible by Riemann–Hurwitz). Together with six group-order-two classes, these are the 19 remaining cases. We have not shown that any of them are Jacobians.

## Reproduce

Start in this directory. The searches use C++17, and the short witness check uses Python 3. The optional polarization inventory uses NumPy and SymPy and reads the published lattice catalogue.

```sh
g++ -O3 -std=c++17 ../genus2.cpp -o /tmp/f101-g2
g++ -Wall -O3 -std=c++17 cover.cpp -o /tmp/f101-g2-cover
/tmp/f101-g2 | sed -n 's/^candidate //p' > /tmp/f101-g2-models
/tmp/f101-g2-cover < /tmp/f101-g2-models | diff - results.txt
/tmp/f101-g2-cover --second < /tmp/f101-g2-models | diff - results.txt
python3 witness.py | diff - witness.txt
curl -fLsS https://www.math.uni-sb.de/ag/schulze/Hermitian-lattices/D-43/dim4 -o /tmp/f101-d43
OPENBLAS_NUM_THREADS=1 python3 involutions.py /tmp/f101-d43 | diff - involutions.txt
```

See the [original note](../README.md#5-effect-on-the-lattice-list) for the catalogue citation and hash. This calculation has not been externally peer reviewed.

Follow-up: [exact elliptic double-cover enumeration](../elliptic-cover/README.md) rules out all 13 elliptic-quotient cases. The six classes with trivial rational curve automorphisms remain.
