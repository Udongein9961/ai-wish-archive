import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import { varianceDistance } from './check-four-long-spine.mjs';

const indicator = predicate => Number(predicate);
const polynomial = leaves => specialization(leaves.map(e => e + 1));
const variance = leaves => varianceDistance(leaves.map(BigInt), 5);

function fifthCoefficient([a, b, c, d, e]) {
  return indicator(b === 0) + indicator(d === 0) + 2 * indicator(a + c === 1)
    + 2 * indicator(c + e === 1) + 2 * indicator(a + d === 1)
    + 2 * indicator(b + e === 1) + indicator(b + d === 2) + indicator(a + c + e === 3);
}

let totalSamples = 0, degreeFive = 0, highCoefficient = 0;
for (let a = 1; a <= 4; a++) for (let b = 0; b <= 4; b++) {
  for (let c = 0; c <= 4; c++) for (let d = 0; d <= 4; d++) for (let e = 1; e <= 4; e++) {
    const leaves = [a, b, c, d, e];
    const row = polynomial(leaves);
    totalSamples++;
    if (row.findIndex(coefficient => coefficient !== 0n) !== 5) continue;
    degreeFive++;
    assert.equal(row[5], BigInt(fifthCoefficient(leaves)));
    if (row[5] >= 4n) highCoefficient++;
  }
}

const fifthExceptions = [[1, 0, 1, 2, 1], [1, 0, 0, 2, 2]];
assert.deepEqual(fifthExceptions.map(variance), [1076n, 1108n]);
assert.deepEqual(fifthExceptions.map(leaves => polynomial(leaves).slice(5, 7)), [[5n, 29n], [5n, 33n]]);

let sixthSamples = 0, varianceSamples = 0;
function checkSixth(leaves, expected) {
  assert.deepEqual(polynomial(leaves).slice(5, 7), [4n, BigInt(expected)]);
  sixthSamples++;
}

for (const sum of [...Array.from({ length: 10 }, (_, i) => i + 3), 31, 101]) {
  const small = indicator(sum === 3);
  checkSixth([1, 0, 1, sum, 1], 2 * sum + 20 + small);
  checkSixth([1, 0, 0, sum, 2], 2 * sum + 24 + small);
  checkSixth([1, 0, 0, 2, sum], sum + 22 + small);

  const constant = variance([1, 0, sum - 1, 2, 1])
    - 36n * BigInt(2 - sum) ** 2n + 8n * BigInt(2 - sum);
  for (let a = 1; a < sum; a++) {
    const c = sum - a;
    const leaves = [a, 0, c, 2, 1], difference = BigInt(a - c);
    checkSixth(leaves, c + 18 + indicator(a === 1) + 2 * indicator(c === 1) + small);
    assert.equal(variance(leaves), constant + 36n * difference ** 2n - 8n * difference);
    varianceSamples++;
  }
}

for (let sum = 4; sum <= 16; sum++) {
  const constant = variance([2, 0, 0, sum - 2, 1])
    - 42n * BigInt(4 - sum) ** 2n + 56n * BigInt(4 - sum);
  for (let a = 2; a <= sum - 2; a++) {
    const d = sum - a, difference = BigInt(a - d);
    assert.equal(variance([a, 0, 0, d, 1]), constant + 42n * difference ** 2n - 56n * difference);
    varianceSamples++;
  }
}

console.log(JSON.stringify({ totalSamples, degreeFive, highCoefficient,
  sixthSamples, varianceSamples, exceptionalPolynomials: fifthExceptions.length }));
