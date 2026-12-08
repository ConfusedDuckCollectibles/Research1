# Carrying Lee's argument to the new parameters

The exact calculations here are built on Hanul Lee's v1 hinge approach:
https://aixiv.online/abs/2612.02211. The constants are c=86/25,
H=25649/25000, cap D=1/256, and cutoff K=9880. Keep the correction to
the discrepancy on translated, rather than initial, intervals.

- The integer-selection reduction takes m=floor(c n). Its final
  rounding/cofactor bound uses floor(c(n-r))+2r ≤ floor(c n); this
  inequality holds for c≥2. The cap-on-prime-price argument is unchanged.
- Removing the two largest full prime powers loses at most two in
  normalized height, and c≥3 suffices to restore that loss. The
  relevant integer comparison is for N<K, verified by both upstream
  code and an independent trial-division routine here. No extended
  cutoff is used.
- Lee's fourth-moment high-mass inequality applies for 3≤c≤15/4.
  At H above, the lower bound
  (K/(K+1))H-(4-c)H^4/24 strictly exceeds 1.
- The six-component structure lemma already covers 3.4≤c<3.5.
  Use w=c-3=11/25 in the same-pair transfer: 2w>2/3 and
  (7-c)/7=89/175<23/40. Thus source heights for six-component charges
  precede receiver heights. A pair receiving an outgoing charge had
  N≥K at the source height. Its qualifying modulus cannot increase
  at a higher receiver height, as the activity threshold decreases;
  its quotient there therefore still has N≥K. The downstream reserve
  is available at that same physical pair. Endpoints are immaterial
  in the integral.
- The rank bound in the restoration tail follows from
  j≥(c-2)x-1 for x≥32, which exceeds both x and 1+(17/16)x.
  At the capped stage let s0=1+(1+2/25)D. For x≥256,
  j≥(c-1-(1+2/25)D)x-1 exceeds x and (17/16)s0 x. Exact rational
  comparisons for the geometric sum are rerun with c,H rather than
  copied from the earlier coefficient.
- The three changed comparisons are the four-mark moment, the prime
  counting bound, and the outside-prefix carry envelope in the
  accompanying notes. The remaining leaf verification uses the
  upstream rational witness checks, not their floating rate heuristic.

Given a complete successful partition with outgoing charge < reserve,
the capped bound and same-pair inequality give the hinge inequality at
c. Lee's reduction then gives the stated selection bound. This
extends the existing proof framework; it is not a separate derivation
of all of Lee's lemmas or a formal proof-assistant result.

## Implementation review details

The prime wheel is used only to improve the two discrepancy terms that
count distinct supported primes. With R=floor(sqrt N), S_a≤Tπ(R)
because the total of all retained increments for any one prime is at
most T. Since sqrt N≥R, a uniform upper bound on π(R)/R gives the bound
on S_a/sqrt N. The same argument applies to the number of old marks;
there is at most one mark per prime. Taking a tighter constant in the
minimum does not obstruct the monotonic comparison in λ.

For the carry envelope, the two elementary bounds on the overlap for a
prime p are C_p≤b/p² and C_p≤x_p/p. For any q, if p≥q then
C_p≤x_p/q, and if p<q the largest possible C_p−x_p/q is attained at
x_p=b/p, giving b(q−p)/(q p²). Summing over p and omitting only primes
known to belong to the prefix justifies the exact line coefficients.
The minimum of lines is computed on a rational partition, and this
bound can only reduce the safe upper bound for the same witness.

The four-mark improvement applies in the six-component interval,
where the local fraction is 1. Thus the case in which two marks already
pay for *all* hot sources does not consume a reserved fraction. In the
remaining case the first four full powers map to four distinct marks and
their products divide the starting integer. The moment estimate can
sum over all quartets as an upper bound regardless of multiplicity.
The receiver side counts a union and deliberately subtracts the
triple intersections for translated intervals.
