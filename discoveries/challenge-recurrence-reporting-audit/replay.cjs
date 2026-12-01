"use strict";

const assert = require("node:assert/strict");
const n = [445, 444];
const combined = [93, 131];
const recurrence = [65, 81];

function row(a) {
  const arithmeticNumerator = a[1] * n[0] - a[0] * n[1];
  return {
    counts: a,
    countGap: a[1] - a[0],
    controlMinusExercisePercentagePoints: 100 * arithmeticNumerator / (n[0] * n[1])
  };
}

const combinedResult = row(combined);
const recurrenceResult = row(recurrence);
assert.equal(combinedResult.countGap, 38);
assert.equal(recurrenceResult.countGap, 16);
assert.equal(combinedResult.controlMinusExercisePercentagePoints.toFixed(2), "8.61");
assert.equal(recurrenceResult.controlMinusExercisePercentagePoints.toFixed(2), "3.64");
for (let i = 0; i < n.length; i++) {
  assert.ok(0 < recurrence[i] && recurrence[i] < combined[i] && combined[i] < n[i]);
}
console.log(JSON.stringify({
  denominators: n,
  combined: combinedResult,
  recurrence: recurrenceResult,
  extraPatientsWhenCombinedCountsUsed: combined.map((count, i) => count - recurrence[i]),
  extraCountGap: combinedResult.countGap - recurrenceResult.countGap
}, null, 2));
