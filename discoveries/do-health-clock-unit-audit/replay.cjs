// Node.js; no dependencies, no patient data. Table 3 inputs are public aggregates.
const assert = require('node:assert/strict');
const rows = [
  { clock: 'PC-PhenoAge', d: -0.16, lo: -0.30, hi: -0.02, mean: -0.16, sd: 0.49 },
  { clock: 'GrimAge2', d: -0.32, lo: -0.59, hi: -0.06, mean: -0.002, sd: 1.99 },
];
const fmt = x => Number(x.toFixed(4));
const output = rows.map(({clock, d, lo, hi, mean, sd}) => {
  const scale = d * sd * 12;
  // Independent algebra check: subtract two inverse-transformed values,
  // at multiple arbitrary baselines. Their common intercept cancels.
  for (const z0 of [-2, 0, 1, 4]) {
    const inverse = z => (mean + sd * z) * 12;
    assert.ok(Math.abs(inverse(z0 + d) - inverse(z0) - scale) < 1e-12);
  }
  return {clock, rawContrastMonths: fmt(scale), nominal95CI: [fmt(lo*sd*12),fmt(hi*sd*12)]};
});
assert.deepEqual(output.map(x=>x.rawContrastMonths),[-0.9408,-7.6416]);
const printedExamples = [-0.16,-0.32].map(d => fmt((d*0.49-0.16)*12));
assert.deepEqual(printedExamples,[-2.8608,-3.8016]);
console.log(JSON.stringify({ output, printedExamples }, null, 2));
