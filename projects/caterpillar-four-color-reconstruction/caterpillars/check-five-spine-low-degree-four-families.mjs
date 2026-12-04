import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';

const indicator = predicate => BigInt(predicate);
const specializationOfLeaves = leaves => specialization(leaves.map(x => x + 1));

let firstFamily = 0, secondFamily = 0;
for (let a = 1; a <= 3; a++) {
  for (let c = 0; c <= 3; c++) {
    for (let e = 1; e <= 3; e++) {
      if (a + c + e === 2) continue;
      const row = specializationOfLeaves([a, 0, c, 1, e]);
      const p5 = 5n + 2n * indicator(e === 1) + 2n * indicator(a === 1 && c === 0)
        + 2n * indicator(e === 1 && c === 0) + indicator(a + c + e === 3);
      assert.deepEqual(row.slice(0, 6), [0n, 0n, 0n, 0n, 1n, p5]);
      firstFamily++;
    }
  }
}

for (let b = 0; b <= 3; b++) {
  for (let d = b; d <= 3; d++) {
    if (b + d < 2) continue;
    const row = specializationOfLeaves([1, b, 0, d, 1]);
    const p5 = 8n + 3n * indicator(b === 0) + 3n * indicator(d === 0) + indicator(b + d === 2);
    assert.deepEqual(row.slice(0, 6), [0n, 0n, 0n, 0n, 1n, p5]);
    secondFamily++;
  }
}

assert.deepEqual(specializationOfLeaves([1, 0, 0, 1, 1]).slice(0, 5),
  [0n, 0n, 0n, 0n, 2n]);
console.log(JSON.stringify({ firstFamily, secondFamily, intersection: 1 }));
