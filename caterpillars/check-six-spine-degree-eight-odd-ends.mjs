import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import { roots, signedJet, varianceDistance } from './check-four-long-spine.mjs';

function* simplex(dimension, budget, prefix = []) {
  if (prefix.length === dimension) {
    yield prefix;
    return;
  }
  for (let n = 0; n <= budget; n++) yield* simplex(dimension, budget - n, [...prefix, n]);
}

function comparisons(inner) {
  const [b, c, d, e] = inner.map(BigInt);
  const A = c + e, B = b + d, h = b + e, T = 2n + A + B, K = h + T - 2n;
  const leaves = [1n, b, c, d, e, 1n];
  const polynomial = specialization(leaves.map(n => Number(n) + 1));
  const J11base = 2n * (A ** 3n + B ** 3n) + 27n * (A ** 2n + B ** 2n) + 36n * A * B
    - 12n * h * (A + B) + 6n * h * h + 331n * (A + B) + 936n;
  const correction = BigInt(Number(b === 5n) + Number(e === 5n) + 3 * Number(c === 5n) + 3 * Number(d === 5n));
  const W = varianceDistance(leaves, 6);
  const D = signedJet(leaves, roots[0])[4];
  assert.equal(2n * D - 13n * W, 2560n * h - 4480n * K + 2187n * T * T + 37402n * T - 21856n);
  assert.equal(polynomial[8], 4n);
  assert.equal(polynomial[9], 2n * (A + B + 10n));
  assert.equal(polynomial[10], A * A + B * B + 12n * (A + B) - 2n * h + 76n);
  assert.equal(6n * polynomial[11], J11base + 6n * correction);
  return { W, J12: polynomial[12] };
}

let simplexChecks = 0;
for (const [ib, ic, id, ie, it] of simplex(5, 4)) {
  const b = 17 + 2 * ib, c = 17 + 2 * ic, d = 17 + 2 * id, e = 17 + 2 * ie, t = 2 + 2 * it;
  const left = comparisons([b, c, d, e]), right = comparisons([b + t, c + t, d - t, e - t]);
  const A = BigInt(c + e), B = BigInt(b + d), h = BigInt(b + e), delta = BigInt(t);
  const center = BigInt(2 * b + t) - h;
  assert.equal(right.W - left.W, delta * (720n * center + 432n * (A - B)));
  assert.equal(right.J12 - left.J12, delta * (10n * center + 8n * (A - B)));
  simplexChecks++;
}

let lowCorrections = 0;
for (let mask = 0; mask < 16; mask++) {
  comparisons(Array.from({ length: 4 }, (_, i) => mask >> i & 1 ? 5 : 7 + 2 * i));
  lowCorrections++;
}
console.log({ simplexChecks, lowCorrections });
