import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import { varianceDistance } from './check-four-long-spine.mjs';
import { coefficientsThrough, wordsThrough } from './six-spine-coefficient-data.mjs';

const stencil = wordsThrough([2, 6, 6, 6, 6, 6], 12);
assert(stencil.every(({ word }) => word.slice(1).every(c => c > 0)));
const checks = { interpolation: 0, full: 0, fiveLeafCorrections: 0 };

function leaves([A, B, K, b, c]) {
  return [2n, b, c, c - 2n*b + K, A - 2n - c, B + b - c - K];
}

function* simplex(dimension, degree, prefix = []) {
  if (prefix.length === dimension) {
    yield prefix;
    return;
  }
  for (let n = 0n; n <= degree; n++) yield* simplex(dimension, degree - n, [...prefix, n]);
}

for (const [A, B, K, b, c] of simplex(5, 3n)) {
  const x = leaves([A, B, K, b, c]);
  const common = leaves([A, B, K, 0n, 0n]);
  const [j9, j10, j11, j12] = coefficientsThrough(stencil, x, 12).slice(9);
  const compare = coefficientsThrough(stencil, common, 12);
  const zeroK = coefficientsThrough(stencil, leaves([A, B, 0n, 0n, 0n]), 12);
  const W = 78n*b*b - 78n*b*c + 45n*c*c + (-46n + 9n*A + 24n*B - 78n*K)*b +
    (70n - 27n*A - 18n*B + 45n*K)*c;
  assert.equal(j9, 3n);
  assert.equal(j10, 2n*A + B + 13n);
  assert.equal(j11 - zeroK[11], 2n*K);
  assert.equal(j12 - compare[12], 2n*b*b - (2n*K + 4n)*b + 3n*c);
  assert.equal(varianceDistance(x, 6) - varianceDistance(common, 6), 16n*W);
  checks.interpolation++;
}

for (const t of simplex(5, 3n)) {
  const x = [2n, ...t.map((n, i) => 6n + BigInt(i) + n)];
  const full = specialization(x.map(e => Number(e + 1n)));
  assert.deepEqual(full.slice(0, 13), coefficientsThrough(stencil, x, 12));
  checks.full++;
}

const weights = [0n, 2n, 3n, 2n, 3n, 1n];
for (let mask = 0; mask < 32; mask++) {
  const x = [2n, ...Array.from({ length: 5 }, (_, i) => mask & (1 << i) ? 5n : 6n)];
  const full = specialization(x.map(e => Number(e + 1n)));
  const base = coefficientsThrough(stencil, x, 12);
  assert.deepEqual(full.slice(0, 12), base.slice(0, 12));
  assert.equal(full[12] - base[12], x.reduce((s, e, i) => s + (e === 5n ? weights[i] : 0n), 0n));
  checks.fiveLeafCorrections++;
}
console.log(checks);
