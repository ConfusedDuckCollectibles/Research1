# No bielliptic genus-four curve over F101 has more than 176 points

A smooth genus-four curve over F101 with a rational degree-two map to an elliptic curve has at most **176 rational points**. The [explicit witness](../pure178/elliptic-cover/README.md#point-count-and-smoothness-test) attains it. This extends the previous calculation for one elliptic class to every possible elliptic quotient. It also reduces the **177-point search to one real Weil polynomial**. The six nonbielliptic cases at 178 from the preceding work remain. The unrestricted maximum is still 176–178.

## Every elliptic quotient

If C with at least 177 points maps to E by degree two, its Jacobian splits up to isogeny into E and a complementary threefold. The threefold trace is at least −60 by the Weil bound and integrality. Thus E has trace −15 through −20. The script curves.py enumerates all F101-isomorphism classes by comparing every nonsingular short Weierstrass equation with its rescalings. There are 17 classes.

A genus-four double cover is specified by a rational degree-three line bundle L and a reduced degree-six divisor in |2L|, with both constant-square-class twists. Rational translations act on Pic³ by multiplication by 3. This multiplication is invertible except for traces −15 and −18 (11 base curves). In those cases E(F101)/3E(F101) has order three, and inversion exchanges the two nonzero cosets. The script points.py finds P=(u,v) outside the image of multiplication by three with v not zero.

* **L=3O:** The sections are A(x)+B(x)y, scanned as in the [previous note](../pure178/elliptic-cover/README.md). Affine points with y=0 are counted once. The scan checks 5,359,625,802 normalized sections per base.
* **L=2O+P:** Put t=x−u and write y=v+d t+w t²+z t³+… at P. Write B=b0+b1*t+b2*t² and C=c0+c1*t+c2*t². Every section in |4O+2P| is represented by (A+B*y)/t² with A=t²*C+b0*v+(b0*d+b1*v)*t. Indeed, clearing t² bounds the pole at O by eight; the affine numerator has polynomial coefficient of degree at most four and y coefficient of degree at most two. The two cancellation conditions at −P determine the constant and linear terms of A. To be reduced at O, we require c2 or b2 nonzero. B=0 gives at least a double zero of the section at P, so omit it. Normalize the leading coefficient of B to one and include both twists. This checks 10,614,150,701 sections per extra coset.

For the second scan, at P the first two local coefficients of the section are 2*b0*v and 2*(b0*d+b1*v), using the numerator after accounting for the permitted pole. At −P, after dividing by t², they are c0−b0*w−b1*d−b2*v and c1−b0*z−b1*w−b2*d. Neither pair can vanish simultaneously for a reduced section. Away from t=0 we test the norm A²−f B² after removing the squared common factor G of A and B: G must be squarefree and avoid roots of f; the quotient norm must be squarefree and coprime to G. We remove the t factor first, as the local tests already handle P and −P. For an ordinary norm root the test gives a simple zero upstairs, including at an x-branch point where the local parameter is y.

At P and −P the character of the first local test gives the signed point-score contribution (zero for simple ramification). At other affine points use the numerator since t² is a square. At O use the character of c2, zero in the odd-pole case. The point count of the two twists for a reduced section is #E ± score. C++ emits all absolute scores at least 50; lower scores cannot give 177 on any of these bases. Python independently checks the emitted scores and reducedness.

The scans cover **207,869,296,345** normalized sections across the 17 base classes and 11 nonzero-coset representatives, with overcounting allowed. The supplied audits list the counts of all smooth high-scoring equations, none reaching 177. The portable and native checks were compared on the initial coefficient block over y²=x³+2x+4.

## Six additional exclusions at 177

The script weil177.py enumerates the 15 real Weil polynomials of trace sum −75 by shifting their roots into the positive interval and using the symmetric coefficient bounds from the [178-point enumeration](../CANDIDATE178.md). The [Howe–Lauter gluing criterion](https://aif.centre-mersenne.org/item/10.5802/aif.1990/) eliminates eight by reduced resultant one. Six of the other seven are excluded as follows.

Write E20 for the trace −20 elliptic type. Frobenius generates Z[i] on E20. Its polarized rank-r factor is represented by a Gaussian Hermitian form H of determinant d, with polarization kernel of order d² identified with the gluing kernel. **A norm-two vector forces a bielliptic map:** the reflection s(x)=x−v h(v,x), for h(v,v)=2, acts trivially on the discriminant module because h(v,x) is integral for x in the dual. Extend it by identity through the gluing. Its plus eigenspace has dimension three, so it cannot be the action of a curve involution with that sign, as Hurwitz forbids a genus-three degree-two quotient of a genus-four curve. Strong Torelli gives the other sign on a nonhyperelliptic curve, with invariant elliptic line in the E20 factor. In the hyperelliptic case both signs would lift, already impossible. A norm-one vector instead splits off a principal elliptic factor, which cannot occur in a smooth curve Jacobian.

1. **(T+15)(T+20)³:** The lone elliptic factor glues at exponent 5, so d≤5. The rank-six real Hermite bound gives a vector of norm at most two: γ6·5^(1/3)<3.
2. **(T+20)²(T²+35T+302):** Gluing exponent 2 on the binary Gaussian factor gives d≤4 and minimum at most two by the rank-four real Hermite bound.
3. **(T+20)²(T²+35T+303):** Gluing exponent 3 gives d=3 or 9 in the nonsplit case. For d=9 the other surface would glue through its full 3-torsion. Frobenius plus Verschiebung would then act there as the scalar −20, making (F+V+20)/3 an integral endomorphism on that surface. Its degree would be (P(−20)/3²)²=(3/9)² for P=T²+35T+303, not an integer. Thus d=3 and a short vector gives the exclusion.
4. **(T+16)(T+19)(T+20)²:** Gluing exponent 4 on the Gaussian factor. The complementary elliptic types separate at 2 (their inter-factor reduced resultant is 3). The mod-two Frobenius polynomials on E19 and E20 are coprime: T²+T+1 versus (T+1)². Hence the Gaussian kernel can only glue with E16[4], which has order 16. Thus d≤4 and a short vector gives the exclusion.
5. **(T+20)²(T²+35T+305):** Gluing exponent 5 gives d=5 or 25 in the nonsplit case. Full 5-torsion would imply the integral endomorphism (F+V+20)/5, of degree (5/25)², impossible. For d=5, the Gaussian binary Hermite bound gives minimum ≤3. If the minimum were 3, begin a basis with a shortest vector, which is primitive. Reduce the off-diagonal entry modulo 3 to coordinates in {−1,0,1}. The second norm is at least 3, so the determinant is at least 3·3−2=7, a contradiction.
6. **(T+17)(T+18)(T+20)²:** Splitting off the trace −18 elliptic type has reduced resultant 2. Its restriction of the principal polarization has degree d² with d dividing 2, so d=2 after excluding the split case. The dual of this elliptic inclusion applied to the Abel–Jacobi curve gives a degree-two map onto an elliptic curve of trace −18. The search rules it out.

The only remaining 177-point polynomial is **(T+17)(T+19)²(T+20)**. None of these arguments claims it is realized by a Jacobian.

## Reproduce

C++17 takes OpenMP if available. The extra-coset binary uses AVX512 VBMI when available and a portable reference loop otherwise. SymPy is required only for the Weil calculation.

~~~sh
python3 curves.py | diff - curves.txt
python3 points.py | diff - points.txt
g++ -O3 -std=c++17 -fopenmp scan.cpp -o scan
g++ -O3 -std=c++17 -fopenmp -march=native coset.cpp -o coset
mkdir -p runs cosetruns
while read t a b N r; do
  ./scan "$a" "$b" | LC_ALL=C sort > "runs/$a-$b.txt"
done < curves.txt
while read t a b N u v; do
  ./coset "$a" "$b" "$u" "$v" | LC_ALL=C sort > "cosetruns/$a-$b.txt"
done < points.txt
sha256sum -c expected-log-sha256.txt
python3 verify.py curves.txt runs | diff - base-audit.txt
python3 verify-coset.py points.txt cosetruns | diff - coset-audit.txt
python3 weil177.py | diff - weil177.out
~~~

This work has not been externally peer reviewed.

## Follow-up: no hyperelliptic curve at 177

The [degree-three elliptic-cover calculation](../hyperelliptic-triple-cover/) rules out hyperelliptic curves for the remaining 177-point type. Nonhyperelliptic curves of this type are not excluded.

The [mixed-quotient follow-up](../mixed177/) now rules out the remaining 177-point type entirely. The maximum is 176 or 178.
