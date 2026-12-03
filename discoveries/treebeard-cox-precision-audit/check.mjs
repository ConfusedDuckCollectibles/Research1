// Independent width check on the original ratio scale (no logarithms).
import { readFileSync } from 'node:fs';
import { strict as assert } from 'node:assert';
const rows = readFileSync(new URL('./estimates.csv', import.meta.url), 'utf8').trim().split('\n').slice(1);
for (const row of rows) {
  const [analysis, endpoint, a, b, , , , low, high] = row.split(',');
  const events = Number(a) + Number(b);
  // A slightly smaller critical value is deliberately conservative.
  const minRatio = Math.exp(4 * 1.95996 / Math.sqrt(events));
  const publishedMaxRatio = (Number(high) + .005) / (Number(low) - .005);
  assert(minRatio > publishedMaxRatio);
  let minEvents = 1;
  while (Math.exp(4 * 1.95996 / Math.sqrt(minEvents)) > publishedMaxRatio) minEvents++;
  console.log(analysis, endpoint, minEvents);
}
