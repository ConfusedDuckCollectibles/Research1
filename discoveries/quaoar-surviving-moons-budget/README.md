# Could a swarm of surviving moons have slowed Quaoar?

**Not in the published low-quadrupole model if the moons began with pericenters above about 775 km.** The 775 km value is a conditional crossover, not a measurement. It lets the moons take all of the observed gravity signal, gives the known moon Weywot a mass two quoted standard deviations above its estimate, and even credits Weywot with zero initial orbital angular momentum. At the nominal initial corotation radius, a swarm plus Weywot can take at most **3.025 × 10²⁷ kg m²/s**, versus at least **3.61 × 10²⁷** required by the strongly differentiated fossil-figure models. If Weywot also starts at corotation the budget is at most **2.358 × 10²⁷**.

This is a reproducible extension of an existing angular-momentum calculation, not a new detection or a measurement of Quaoar's interior. The extension is from one circular hidden moon to any number of prograde, equatorial Keplerian moons with a common initial pericenter floor, allowing eccentricity at both endpoints. It also gives a way to test where the argument stops excluding an orbital history.

## Inputs

- [Kiss & Farkas-Takács, arXiv:2612.08295v1, §5](https://arxiv.org/abs/2612.08295v1) gives the original one-moon circular bound, an initial spin of 7.508–7.662 h for the strongly differentiated models, and a slowdown to 8.84 h requiring 3.61–4.01 × 10²⁷ kg m²/s for fixed figure and moment of inertia. We use their radius/density for the nominal oblate model (547.2 km, 1750 kg/m³) and their Weywot orbit radius (13,329 km).
- [Proudfoot et al., robust orbital fit and Eq. (4)](https://arxiv.org/abs/2511.07351v1) gives a reference radius of 549 km and an effective zonal quadrupole J₂ below 0.042 at the quoted 2σ level in their robust fit. The orbit fits have pole-dependent degeneracies. We allow all 0.042 to be from moons, i.e. zero contribution for the oblate body or rings, deliberately favoring the satellites.
- [Margoti et al., arXiv:2610.30494v1](https://arxiv.org/abs/2610.30494v1) estimates Weywot's mass from barycentric motion at (1.485 ± 0.360) × 10¹⁸ kg in their analysis. It is an illustrative input for the fossil model, not part of a joint fit. The high value is 2.205 × 10¹⁸ kg, not a hard physical bound. [Margoti et al., oblate occultation model](https://doi.org/10.3847/1538-4357/ae907e) provides the nominal 566.1 km equatorial surface for the surface-only comparison.
- [Braga-Ribas et al.](https://doi.org/10.3847/2041-8213/ae4751) report an occultation feature near 5676 km; under the putative satellite interpretation and the [illustrative mass used by Madeira et al.](https://doi.org/10.3847/PSJ/ae81a8) (2 × 10⁻⁵ of Quaoar's mass), it could contribute at most 0.0162 × 10²⁷, or about 0.45% of the minimum required transfer, even granting zero initial orbital momentum. The feature's interpretation and mass are not established by this calculation.

## Derivation

Let the initial pericenter of each hidden moon be at least r₀. Its initial specific angular momentum is √[GM qᵢ(1+eᵢ)] ≥ √(GM r₀), for pericenter qᵢ and eccentricity eᵢ. For final semimajor axis a and eccentricity e, its final specific angular momentum is √[GM a(1−e²)]. The time-average of r² is a²(1+3e²/2), found by integrating (1−e cos E)³ over uniform eccentric anomaly E with the time weight included. For an equatorial orbit the positive **zonal** J₂ contribution is j = m ⟨r²⟩/(2MR²) to leading order in the inner-to-outer distance ratio and satellite mass fraction. A stationary eccentric wire can also have nonzonal terms; we use only the positive zonal coefficient, not an eccentric-orbit fit to Weywot.

When the transfer is positive, the numerator in the following ratio is nonnegative. At fixed a it decreases with e while the denominator increases:
 
    ΔL / j ≤ 2 M R² √(GM) · [√(a(1−e²)) − √r₀] / [a²(1+3e²/2)].

Thus the circular case is a uniform upper bound. For a/r₀ = x ≥ 1, maximize x⁻³ᐟ² − x⁻²: its maximum is 27/256 at x = 16/9. Nonpositive-transfer bodies also satisfy the resulting upper bound. Since every j is nonnegative, the same bound holds for the sum:

    Σ ΔL ≤ 2 M R² √(GM) · (27/256) · J₂,allowance / r₀^(3/2).

This reproduces the optimization in Eq. (21) in the one-circular-moon limit. Allowing the optimizer even when the moon cannot stably orbit there weakens the bound conservatively. Weywot, the outer tracer, is not charged against this extra-moon J₂ allowance. Weywot's known endpoint gives an absolute prograde upper bound m_W√(GM a_W) ignoring its initial orbit and eccentricity.

| Minimum initial pericenter for extras | Extras' max | Plus nominal Weywot | Plus high Weywot |
|---|---:|---:|---:|
| Equatorial surface, 566.1 km | 2.132 | 3.667 | 4.411 |
| 1000 km | 0.908 | 2.443 | 3.187 |
| Minimum nominal initial corotation, 1140.5 km | 0.746 | 2.281 | 3.025 |

All budget columns are in 10²⁷ kg m²/s. The surface-only bound by itself does **not** exclude the fossil history. Solving the bound against 3.61 gives the 775.1 km crossover (above it, insufficient budget), about 68% of nominal initial corotation. Corotation is the circular outward-tide starting point from the original paper, not an assertion about where eccentric trajectories must start.

## Scope and replay

The result is an endpoint bound, not a migration simulation or confidence interval. The assumptions include fixed masses, fixed body inertia, no external torques, negligible satellite spins, a quadrupole-dominated exterior field for the extra moons and the reported low-J₂ solution. Close-in moons relative to Weywot satisfy the hierarchy more closely than ones near Weywot’s orbit. Resonant or time-dependent effects, higher multipoles, orbital inclinations or retrograde endpoints, a moon that was lost, and changing body inertia are not excluded. The mean-motion angular momentum estimate neglects small mass-ratio corrections; it is not meant for massive binary companions. Putting multiple moons at the mathematical optimal radius does not imply they could coexist there. There is no new claim about what mechanism actually shaped Quaoar.

Run `python3 check.py` (standard library only). It reproduces the table, independently integrates the eccentric-orbit average, and grid-checks the analytic maximum.
