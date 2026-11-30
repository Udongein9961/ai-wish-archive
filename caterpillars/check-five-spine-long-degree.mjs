import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';

function coefficients(leaves) {
  const row = specialization(leaves.map(e => e + 1));
  return [row.findIndex(x => x !== 0n), row[7], row[8]];
}

const odd = [0, 2, 4, 6, 8, 10], even = [1, 3, 5, 7, 9];
function ends(length) {
  const result = Array(length).fill(0);
  result[0] = result[length - 1] = 1;
  return result;
}

const eleven = [];
for (const i of even) for (const j of odd) {
  const leaves = ends(11);
  leaves[i]++;
  leaves[j]++;
  eleven.push(leaves);
}
for (const [i, a] of even.entries()) for (const b of even.slice(i)) {
  const leaves = ends(11);
  leaves[a]++;
  leaves[b]++;
  eleven.push(leaves);
}
const twelve = odd.map(i => {
  const leaves = ends(12);
  leaves[i]++;
  return leaves;
});

for (const [length, cases, expected] of [[11, eleven, 21n], [12, twelve, 20n], [13, [ends(13)], 8n]]) {
  let maximum = 0n;
  for (const leaves of cases) {
    const [degree, seven, eight] = coefficients(leaves);
    assert.equal(degree, 7);
    assert.equal(seven, 1n);
    if (eight > maximum) maximum = eight;
  }
  assert.equal(maximum, expected);
  console.log({ length, cases: cases.length, maximum: String(maximum) });
}

const samples = [[4, 4, 4, 4, 4], [4, 8, 4, 11, 7], [9, 4, 5, 17, 6]];
for (const leaves of samples) assert.deepEqual(coefficients(leaves), [7, 1n, BigInt(leaves[1] + leaves[3] + 3)]);
console.log({ targetFormulaChecks: samples.length });
