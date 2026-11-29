import assert from 'node:assert/strict';

// Rounded already-annualized study values (Tables S5 and S6).
const printedRates = [
  [42, 0, 35, 31], [46, 0, 0, 5], [159, 0, 59, 77],
  [460, 202, 83, 375], [0, 12, 58], [0, 24, 26],
  [0, 0, 28], [99, 60, 57], [0, 0, 65],
];
const published = [
  [27, 4, 178], [13, 1, 198], [74, 24, 231],
  [280, 156, 503], [23, 2, 243], [17, 1, 266],
  [9, 0, 377], [72, 19, 273], [22, 2, 246],
];
const z = 1.959963984540054;
let exact = 0;
printedRates.forEach((r, i) => {
  // Solve the intercept score sum(y - exp(beta)) = 0 via bisection.
  // Feed already-annualized rates as y, i.e., as fractional event counts.
  let a = -30, b = 10;
  for (let j = 0; j < 90; j++) {
    const m = (a + b) / 2;
    const score = r.reduce((s, y) => s + y / 100 - Math.exp(m), 0);
    if (score > 0) a = m; else b = m;
  }
  const beta = (a + b) / 2;
  const hessian = r.length * Math.exp(beta);
  const V = [Math.exp(beta), Math.exp(beta-z/Math.sqrt(hessian)),
    Math.exp(beta+z/Math.sqrt(hessian))];
  const err = V.map((v,j) => Math.round(100*v)-published[i][j]);
  if (err.every(e=>e===0)) exact++;
  assert(err.every(e=>Math.abs(e)<=2));
  console.log(i+1, V.map(a=>a.toFixed(6)).join(' '), 'rounded deviations:', err.join(' '));
});
assert.equal(exact, 8);

// Validate the key incompatibility with integers only. At a displayed
// 0.58, the lowest rate that rounds into that cell is 115/200.
const aspirinRightEndpoints = [629, 615, 605, 592, 580, 346];
const twiceMinPY = aspirinRightEndpoints.reduce((a,b)=>a+b);
assert.equal(twiceMinPY, 3367);
assert(115*twiceMinPY > 7*100*2*200);
const share = (204*3)/(204*3 + 125*2 + 50);
assert(share > 2/3);
assert.equal(4/912*100, 25/57);
console.log('verified independent reconstruction, exact rate-bound inequality, and comparator share');
