# Two ordinary Weil types cannot give 85 points over F25

Neither of the shifted real Weil polynomials

$$
(x-1)^4(x^3-7x^2+11x-1),\qquad (x-1)^4(x^3-7x^2+12x-2)
$$

occurs for a smooth, projective, geometrically connected genus-seven curve. Each would give 85 rational points. This leaves two candidates in our census; the unrestricted maximum is still **84 or 85**. This result is computer-assisted, prepared with AI assistance, and not externally peer reviewed.

## The reduction

Let $E$ be the ordinary elliptic curve $y^2=x^3+3x+2$, defined over F5 with trace 1, hence trace −9 over F25. Write $x=F+V+10$ for the shifted real variable. The ordinary fourfold belonging to $(x-1)^4$ and its complementary threefold have the same finite gluing kernel. On the fourfold $x-1=0$; on the complement $x-1$ has degree $4^2$, by evaluating either cubic at 1. Thus the determinant of the restriction of the Jacobian polarization is 1, 2 or 4.

Determinant one would split the Jacobian polarization. Determinant two, and determinant four with elementary kernel, both give an involution by the [Howe–Lauter sign argument](https://aif.centre-mersenne.org/articles/10.5802/aif.1990/). The quotient has genus three or four, according to the sign of the induced involution on the Jacobian. Genus four forces the cover to be étale, contrary to the odd rational point count. Genus three forces a ramified double cover, whose injective pullback has polarization twice the quotient's principal polarization, with determinant $2^3$, not 2 or 4. So only the cyclic determinant-four Hermitian case remains.

The endomorphism order is $O=\mathbb Z[w]$, with $w^2-w+5=0$, class number one and discriminant −19. Here $w$ is the fifth-power Frobenius. The determinant-four cyclic Hermitian module embeds in a unimodular rank-five module by gluing to a rank-one norm-four lattice via an anti-isometry of their $O/(4)$ discriminant modules. Such an anti-isometry exists because the norm from the unramified quadratic order modulo four onto $(\mathbb Z/4)^{\times}$ is onto. The rank-four module is exactly the resulting norm-four vector's orthogonal complement.

We enumerate these complements from [Schiemann's rank-five table](https://www.math.uni-sb.de/ag/schulze/Hermitian-lattices/D-19/dim5). The replay checks the number of representatives, their mass and the exact trace Gram determinants and short-vector counts. The result is identical under integral basis reversal: 1,063 norm-four marks up to sign, 721 excluded by an elliptic map of degree at most two (the elliptic target has 35 points), 322 excluded by a birational pair of determinant at most five, and 20 left. Allowing nonprimitive marks merely enlarges the search. For a pair of degree maps with Hermitian cross term $c$, the possible generic degree onto the image must divide both degrees and $c$, and equality with either degree makes the maps dependent. For a birational pair the image has arithmetic genus one plus the Gram determinant.

All 20 survivors have a pair of degrees (5,5) with determinant six and cross term $\pm(2w-1)$. The pair is birational and the image would be smooth, because its arithmetic genus and the normalization genus are both seven.

## Exhausting the common surface

The surface class is the same as the [ordinary determinant-six class in the 86-point problem](../genus7-f25-86-ordinary-surface-exclusion/). Its polarization has determinant six and kernel killed by six. Since $E(\mathbb F_{25})$ has order 35, all rational line bundles of the class are translates of one system. Signs of the cross term are equivalent under negating one factor. We use the earlier two-companion-graph construction for its six-dimensional section space, and test the new rational point count **85**, not 86.

Both complete projective traversals find the exact same 96 sections with 85 points. Every one is singular. The separate check using two transverse local expansions verifies **three rational singularities on each of the 96 divisors**. This excludes a smooth image without requiring any extension-field point count.

Run `bash replay.sh` with Python 3, a C++20 compiler, curl and Bash; AVX2 is optional. It downloads the pinned source and Schiemann data, checks the classification file hash, compares the marking censuses, compares the two full point-count traversals, and independently verifies all 96 singularity certificates.
