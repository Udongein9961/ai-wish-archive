import assert from 'node:assert/strict';
import { specialization, spineTwoColors } from './coloring-polynomial.mjs';
import { roots, signedJet, varianceDistance } from './check-four-long-spine.mjs';
import { coefficientsThrough, wordsThrough } from './six-spine-coefficient-data.mjs';
import { omegaBoundaryJet } from './six-spine-omega-boundaries.mjs';

const positive = wordsThrough(Array(6).fill(7), 13);
assert(positive.every(({ word }) => word.every(c => c !== 0)));
const higherPositive = positive.filter(({ weight }) => weight > 9);
const mod3 = n => (n % 3n + 3n) % 3n;
const m6 = leaves => leaves.reduce((sum, e, i) => e !== 6 ? sum : sum + (i === 0 || i === 5 ? 1n : 2n), 0n);

let fullChecks = 0;
for (let mask = 0; mask < 64; mask++) {
  const leaves = Array.from({ length: 6 }, (_, i) => (mask >> i) & 1 ? 6 : 8 + 2 * ((mask + i) % 5));
  const x = leaves.map(BigInt);
  const pure = coefficientsThrough(higherPositive, x, 13);
  const alternating = spineTwoColors(6, leaves[0] + leaves[2] + leaves[4], leaves[1] + leaves[3] + leaves[5]);
  const full = specialization(leaves.map(n => n + 1));
  assert.equal(full[12], pure[12] + alternating[12]);
  assert.equal(full[13] - pure[13] - alternating[13], m6(leaves));
  const [a, b] = omegaBoundaryJet(leaves, leaves.map(e => e > 6), x, 6, false)[6];
  assert.equal(a % 27n, 0n);
  assert.equal(b % 27n, 0n);
  assert.equal(mod3(-(a + b) / 27n), mod3(m6(leaves)));
  fullChecks++;
}

function* simplex(variables, degree, prefix = []) {
  if (prefix.length === variables) {
    yield prefix;
    return;
  }
  for (let n = 0n; n <= degree; n++) yield* simplex(variables, degree - n, [...prefix, n]);
}

function combination(T, K, h, x, z) {
  const endSum = T - K + h, middleSum = K - 2n * h, y = x + z;
  const leaves = [endSum + x, h + y, middleSum + z, middleSum - z, h - y, endSum - x].map(e => e / 2n);
  assert(leaves.every(e => e % 2n === 0n));
  const Q = 4n * coefficientsThrough(higherPositive, leaves, 13)[13];
  const W = varianceDistance(leaves, 6), D = signedJet(leaves, roots[0])[4];
  return 40n * Q - W + 2n * D - (40n * K - 224n) * (z * z - 4n * h);
}

let interpolationChecks = 0;
for (const [t, k, h0, x0, z0, h1, x1, z1] of simplex(8, 3n)) {
  const T = 120n + 4n * t, K = 120n + 4n * k;
  const h = 40n + 4n * h0, x = 4n * x0, z = 4n * z0;
  const u = 40n + 4n * h1, v = 4n * x1, w = 4n * z1;
  const coefficient = 22n * K - 21n * T - 17n - 7n * (h + u);
  assert.equal(combination(T, K, u, v, w) - combination(T, K, h, x, z), 16n * (u - h) * coefficient);
  interpolationChecks++;
}

console.log({ fullChecks, interpolationChecks });
