// Independent fixed-field check for the simple law in C3PO Eq. (7).
const cap = (u, v) => 1 - 1 / ((1 + u) * (1 + u + v));
const u0 = 2.1e-10 / 1.2e-10;
const v0 = 6.67430e-11 * 2 * 1.98847e30 / (1e4 * 1.496e11)**2 / 1.2e-10;
let samples = 0;
for (const u of [0, 0.03, 0.3, 1.144, u0, 1.785, 20]) {
  for (const v of [0.02, 0.21, v0, 13, 90]) {
    let observed = 0;
    for (let j = 0; j <= 4000; j++) {
      const angle = Math.PI * j / 4000;
      const x = u + v * Math.cos(angle);
      const y = v * Math.sin(angle);
      const radius = Math.hypot(x, y);
      const mu = radius / (1 + radius);
      const ratio = Math.hypot(mu*x - u*u/(1+u), mu*y) / v;
      if (ratio > cap(u,v) + 1e-12) throw Error("upper bound");
      observed = Math.max(ratio, observed);
      samples++;
    }
    if (Math.abs(observed - cap(u,v)) > 1e-12) throw Error("sharpness");
  }
}
const un = 1.144; // Newtonian external field in Pflamm-Altenburg Sec. 6.1
const s = Math.sqrt(0.25 + 1/un);
const nu = 0.5 + s;
const radialLower = nu - 1/(4*un*s);
console.log({samples, c3poAccelCap:cap(u0,v0), c3poSpeedCap:Math.sqrt(cap(u0,v0)),
  c3poDominatedLimitAtSameNewtonianInput:cap(un,0), qumondRadialLower:radialLower, qumondRadialUpper:nu});
