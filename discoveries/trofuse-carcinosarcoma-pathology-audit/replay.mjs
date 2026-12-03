import assert from "node:assert/strict";

// Entries are [started, at risk at snapshot, cumulatively censored].
// Fig. 3A = all randomized; Appendix Fig. S5 = excluding local carcinosarcoma.
const all = [[386, 166, 88], [390, 132, 79]];
const non = [[359, 164, 86], [369, 124, 77]];
const local = all.map((a, i) => a.map((v, j) => v - non[i][j]));
const events = ([n, r, c]) => n - r - c;
const d = local.map(events);
assert.deepEqual(local, [[27, 2, 2], [21, 8, 2]]);
assert.deepEqual(d, [23, 11]);
assert.deepEqual(all.map((a, i) => events(a) - events(non[i])), d);

// Common denominator 27*21; all 3*3 possible completions (0, 1 or 2).
const nums = [];
for (let i = 0; i <= local[0][2]; i++)
  for (let j = 0; j <= local[1][2]; j++)
    nums.push((d[0] + i) * local[1][0] - (d[1] + j) * local[0][0]);
const den = local[0][0] * local[1][0];
const pct = (num, denom) => (100 * num / denom).toFixed(4);
assert.equal(nums.length, 9);
assert(Math.min(...nums) > 0);
console.log("Local death counts:", d);
console.log("Local crude mortality difference bounds, points:",
  pct(Math.min(...nums), den), pct(Math.max(...nums), den));

// Fig. S5 excludes local cases. Appendix Table S4 central-versus-local:
// central carcinosarcoma = 23 from local carcinosarcoma, 1 local endometrioid,
// 4 local nonendometrioid. The overlaps by arm and assigned event splits
// below are synthetic witnesses, NOT facts reported by the trial.
const overlap = [13, 10];
const extra = [1, 4];
const exDeaths = [0, 2];
assert.equal(overlap[0] + overlap[1], 23);
assert.equal(extra[0] + extra[1], 5);
assert.equal(local[0][0] + local[1][0] - 23, 25);
const witnesses = [[9, 10], [12, 7]];
for (const w of witnesses) {
  const central = w.map((v, i) => {
    const m = overlap[i];
    assert(v >= 0 && v <= m && v <= d[i]);
    assert(m - v <= local[i][0] - d[i]); // censored cases completed alive
    assert(exDeaths[i] <= events(non[i]));
    assert(extra[i] - exDeaths[i] <= non[i][0] - events(non[i]));
    assert.equal(overlap[i] + extra[i], 14);
    return v + exDeaths[i];
  });
  assert.equal(central[0] + central[1], 21);
  console.log("Compatible central deaths:", central, "denominators [14,14]; difference, points",
    pct(central[0] - central[1], 14));
}
