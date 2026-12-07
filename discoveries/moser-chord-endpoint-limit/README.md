# The near-straight limit for Moser's prescribed-chord worms

**Result.** The endpoint limit asked for in Question 5.3 of [Ognissanti, *Unit arcs with prescribed chord*](https://arxiv.org/abs/2612.07404) exists. In fact, if (H(t)) is the smallest area of a convex cover for all unit-length arcs with endpoint distance (t), then
[
H(t)=csqrt{1-t}+O((1-t)^{3/2}), qquad
rac1{sqrt6}+rac1{140}le cle rac1{sqrt2}.
]
The bounds are about **0.41539 to 0.70711**, improving both previously stated endpoint bounds, about 0.40825 to 1.11072. We identify (c) as the attained minimum of a scale-free graph-cover problem and give a certified approximation procedure in principle. We do **not** evaluate the exact numerical value of (c), settle unimodality, or solve the original Moser worm problem.

**Picture in words.** A unit string whose ends are almost a unit apart has very little slack. Stretch the picture vertically by the inverse square root of that slack. The nearly straight strings then look like graphs with a fixed bound on the integral of their squared slope. At this scale, a small ordinary rotation becomes a tilt that adds a straight line to the graph. The smallest cover for those rescaled graphs is the constant.

## 1. Two uniformly close families

Write (arepsilon=1-t>0). Orient each arc with endpoints ((0,0),(t,0)), and use its unit-speed parametrization (sin[0,1]). Let
[
S_arepsilon(x,y)=(x,y/sqrt{arepsilon}),quad
mathcal E={fin H^1([0,1]): f(0)=f(1)=0, int_0^1 f'(s)^2,dsle2}.
]
Each arc has (0le s-x(s)learepsilon), because (1-x'(s)ge0) and its integral is (arepsilon). Also (y'^2=1-x'^2le2(1-x')) almost everywhere. Thus (f=y/sqrt{arepsilon}) belongs to (mathcal E), and after applying (S_arepsilon) the arc is pointwise within (arepsilon) of the graph ((s,f(s))). This uses the arclength parameter, not monotonicity of (x).

Conversely, for every (finmathcal E) the graph ((ts,sqrt{arepsilon t}f(s))) has length at most (t+	frac12arepsilonint f'^2le1), by (sqrt{1+u}le1+u/2). It has chord (t). If the length is smaller than one, append a back-and-forth along a subsegment of the endpoint chord, preserving endpoints and including the graph. For (tge1/2) the length deficit is at most (1-tle t), so the required subsegment exists. The padded part lies within the convex hull already. After (S_arepsilon), the graph part is uniformly (O(arepsilon)) from ((s,f(s))), since (1-sqrt t=O(arepsilon)) and (sup_{mathcal E}|f|_inftyle1/sqrt2).

## 2. What happens to rigid motions

Let (mathcal G) consist of
[
(x,y)longmapsto (a x+d, b y+u x+v),qquad a,bin{-1,1},quad d,u,vinmathbb R.
]
These maps form an area-preserving group. Let (c_*) be the infimal area of a compact convex (K) containing a (mathcal G)-image of every graph in (mathcal E).

If a particular bounded (K) hosts a graph, the images of its endpoints bound its placement's translations and shear (u), uniformly in the graph. For bounded (u), choose the physical orthogonal matrix
[
O_arepsilon=
egin{pmatrix}
asqrt{1-arepsilon u^2}&-absqrtarepsilon,u\
sqrtarepsilon,u& bsqrt{1-arepsilon u^2}
end{pmatrix}.
]
The conjugate (S_arepsilon O_arepsilon S_arepsilon^{-1}) is within (O(arepsilon)) of (left(egin{smallmatrix}a&0\u&bend{smallmatrix}ight)). Conversely, if a normalized orthogonal placement sends a chord ([(0,0),(t,0)]) into a uniformly bounded set, the lower-left entry of the conjugate is bounded by the endpoint displacement divided by (t). By orthogonality its off-diagonal entry before conjugation is then (O(sqrtarepsilon)), and each diagonal entry is within (O(arepsilon)) of a sign. The corresponding shear map differs from the conjugate by (O(arepsilon)). Translations can be kept the same in normalized coordinates. These comparisons are uniform whenever the containing set lies in a fixed ball.

## 3. Uniform control of covers and the rate

A chord-horizontal arc has horizontal span (Lle(1+t)/2): its total horizontal variation is at least (2L-t) and at most one. If its vertical span is (W), its vertical variation is at least (2W). The triangle inequality applied to the integral of ((|x'|,|y'|)) yields (1gesqrt{t^2+4W^2}). By translations after chord alignment the following rectangle is a cover:
[
H(t)le R(t):=rac{1+t}{4}sqrt{1-t^2}.
]
In particular near-minimizers have normalized area bounded independently of (arepsilon).

For a normalized near-minimizer we first fix coordinates **before** applying (S_arepsilon): move its contained copy of the symmetric two-segment unit arc to canonical endpoints and upward apex. The resulting normalized cover contains the triangle with vertices ((0,0),(t,0),(t/2,sqrt{1+t}/2)). For (t) close to one it contains a fixed disk (B_r(z)) with (r>0). Any convex set of area at most (M) containing that disk is contained in (B_{M/r}(z)): a point at distance (D) gives a triangle of area (rD) with the diameter perpendicular to its displacement. This rules out skinny outliers after normalization. Moving the cover first by a rigid motion does not change its universality.

For the limiting problem (operatorname{osc} flerac12int |f'|le1/sqrt2), so the width-one rectangle of height (1/sqrt2) works. The same disk argument applies to a minimizing sequence for (c_*), after fixing contained copies of one nondegenerate tent graph by the inverse of their (mathcal G)-placements. By compactness of bounded convex bodies in Hausdorff distance there is a subsequential limit with the limiting area. For each (f), endpoints bound the placement parameters, so a further subsequence of its placements survives in that limit. The subsequence is allowed to depend on (f); the body is fixed. Thus (c_*) is attained.

For the upper estimate, expand a minimizing limiting cover by a disk of radius (Carepsilon). Section 1 approximates each scaled unit arc by a graph, and Section 2 replaces the graph's placement by an actual normalized rigid motion, both with uniform errors. Thus the enlarged body covers the normalized finite-chord family. For the lower estimate take a normalized cover within (arepsilon) of (H(t)/sqrtarepsilon), in the uniformly bounded coordinates just proved. Each graph has an (O(arepsilon))-close subset of some normalized padded arc. For its actual placement in the normalized cover, the conjugated orthogonal matrix and its shear replacement are bounded uniformly. Enlarging by another disk of radius (C'arepsilon) gives a limiting graph cover. Steiner's area formula and the uniform perimeter bounds for convex bodies inside a fixed ball show an (O(arepsilon)) area cost in either direction. Hence
[
left|H(1-arepsilon)/sqrtarepsilon-c_*ight|=O(arepsilon),
]
including for arcs with backtracking or self-intersections. This gives (c=c_*) and the asserted rate.

The rectangle also places the smallest maximizing chord (D) below **0.945**. Indeed (R) decreases for (t>1/2), and (R(189/200)<7/44<1/(2pi)) using (pi<22/7). The semicircle gives (H(2/pi)ge1/(2pi)). The earlier upper bound for (D) was 0.9793.

## 4. A strictly stronger lower bound: two graph witnesses

Put (A=sqrt6, M=A/4, h=1/sqrt2). Both (P(s)=As(1-s)) and (V(s)=2hmin(s,1-s)) belong to (mathcal E), each using energy exactly 2. Fix the covered copy of (P) to its canonical position by applying an inverse group map to the cover. Its hull has area (A/6=1/sqrt6), vertical range ([0,M]), and full horizontal chord ([0,1]).

For any placed copy of the tent (V), the midpoint of the endpoint heights differs from the apex height by (h) in absolute value. This holds regardless of horizontal translation, either reflection, or shear. Let (ell=1/70) and (r=h-M-ell>0). If both endpoints and apex lie strictly between (-ell) and (M+r), that difference is strictly less than (h). So at least one of the three vertices lies at or below (-ell), or at or above (M+r).
- A vertex at or below (-ell) adds a triangle of area at least (ell/2=1/140) below the parabolic hull, with base its full chord.
- A vertex at or above (M+r) forms a triangle with the parabolic slice at height (M-r), of length (2sqrt{r/A}). The part above (M) has area at least (r^{3/2}/(2sqrt A)>1/140). The formula comes from similar triangles; for greater height the excess increases. The last inequality follows from (r>803/10000) and (A<49/20), so (r^3>A/4900).

No alignment of the two horizontal spans is assumed. Adding either area to the fixed parabolic hull proves the lower bound.

## 5. Certified finite approximation in principle

For any rational (delta>0), produce a finite rational polygonal (delta)-net of (mathcal E) in sup norm. On a uniform mesh, linear interpolation contracts energy by Cauchy–Schwarz and has uniform error tending to zero by the bound (|f(x)-f(z)|lesqrt{2|x-z|}). Contract the heights slightly to make energy slack, round the finitely many heights on a sufficiently fine rational mesh, and enumerate all bounded height vectors satisfying the exact rational energy inequality. Include the rational tent of height (1/2).

The optimal cover area (c_delta) of this finite graph family is a semialgebraic minimization. One may restrict to convex hulls of the placed vertices, fix the rational tent, and bound coordinates and placement parameters by the disk argument. Area comparisons for a finite hull are expressible by finitely many polygon orders and determinant inequalities, so rational thresholds are decidable by real quantifier elimination. Every graph of (mathcal E) lies within vertical error (delta) of a net graph. Applying the latter's placement preserves that vertical error exactly. Enlarging a finite-family minimum by (delta) therefore proves (c_deltale cle c_delta+Cdelta+pidelta^2), with an explicit uniform perimeter constant (C) from the fixed tent and rectangle bound. This is an algorithm for certified intervals of arbitrary width, not a claim that exhaustive quantifier elimination is fast or that it was used to compute (c).

## Verification

The argument is analytic. [check.py](check.py) checks the rational margins, validation cases for the polygonal energy approximation, and the near-identity conjugation calculations; it is supplementary, not a replacement for the proof. Run it with Python 3. The [original preprint](https://arxiv.org/html/2612.07404v1#S5) states the endpoint question and the previous bounds. Also see [Keller's separate bounds for the original convex-cover problem](https://arxiv.org/abs/2609.21968), which are not changed by this note.

Independent AI-assisted mathematical proof. Not externally peer reviewed.
