import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import { statistics } from './coloring-weight-taylor.mjs';

const X = [[0, 0], [0, 1], [0, 5], [1, -6], [1, -5], [1, -3], [1, 0]];
const Y = [[0, 0], [0, 1], [0, 3], [0, 6], [1, -5], [1, -4], [1, 0]];
const distances = (v, subtract) => v.flatMap((x, i) => v.slice(i + 1).map(y => subtract(y, x)));
const symbolicDistances = (v) => distances(v, ([m, k], [n, j]) => [m - n, k - j])
  .toSorted(([m, k], [n, j]) => m - n || k - j);
const expected = [1, 1, 2, 3, 3, 4, 5, 5, 6].map(k => [0, k])
  .concat([-11, -10, -8, -7, -6, -6, -5, -5, -4, -3, -1, 0].map(k => [1, k]));
assert.deepEqual(symbolicDistances(X), expected);
assert.deepEqual(symbolicDistances(Y), expected);

function heights(u) {
  const result = [u.reduce((sum, x, i) => i === 0 ? sum : sum + (i % 2 === 0 ? x : -x), 0)];
  for (let i = 1; i < u.length; i++) {
    result.push(result.at(-1) + (i % 2 === 1 ? 1 : -1) * (u[i] - u[i - 1]));
  }
  return result;
}

function predictedDerivative(u, left, right, part) {
  const h = heights(u);
  const power = (exponent) => (-3n) ** BigInt(u.at(-1) + left + right - exponent);
  const body = h.reduce((sum, k, i) => sum + BigInt((i % 2 === 0 ? 8 : 16) - 3 * part) * power(k), 0n);
  return 2n * body - 4n * (power(h[0] + left) + power(h.at(-1) + right));
}

function parts(u, left, right, part) {
  const marked = new Set(u.map(x => x + left));
  return Array.from({ length: u.at(-1) + left + right + 1 }, (_, i) => marked.has(i) ? part : 4);
}

function* templates(count, span, u = [0]) {
  if (u.length === count - 1) {
    yield [...u, span];
    return;
  }
  for (let next = u.at(-1) + 1; next <= span - count + u.length + 1; next++) {
    yield* templates(count, span, [...u, next]);
  }
}

let derivativeChecks = 0;
function verifyDerivative(u, left, right, part) {
  const actual = statistics(parts(u, left, right, part), -1n).taylor;
  assert.equal(actual[0], 0n);
  assert.equal(actual[1], predictedDerivative(u, left, right, part));
  derivativeChecks++;
}

for (const count of [1, 3, 5, 7]) {
  const samples = count === 1 ? [[0]] : Array.from(templates(count, 9));
  for (const u of samples) for (const left of [0, 1, 3]) for (const right of [0, 2]) {
    for (const part of [3, 5, 7]) verifyDerivative(u, left, right, part);
  }
}

const moment = (p, order, k) => p.reduce((sum, x, i) => sum + x * BigInt(2 * i - 3 * order) ** k, 0n);
const fourth12 = [19896317884958331761858017419078564n, 19896170792895695817270655709053860n];
for (let H = 12; H <= 36; H++) {
  const x = X.map(([a, b]) => a * H + b);
  const y = Y.map(([a, b]) => a * H + b);
  const pl = parts(x, H - 11, 3, 3);
  const pr = parts(y, 1, H - 9, 3);
  verifyDerivative(x, H - 11, 3, 3);
  verifyDerivative(y, 1, H - 9, 3);
  assert.equal(predictedDerivative(x, H - 11, 3, 3), predictedDerivative(y, 1, H - 9, 3));
  const l = specialization(pl), r = specialization(pr);
  const order = pl.reduce((sum, n) => sum + n, 0);
  assert.equal(moment(l, order, 2n), moment(r, order, 2n));
  const fourth = [moment(l, order, 4n), moment(r, order, 4n)];
  assert.notEqual(...fourth);
  if (H === 12) {
    assert.deepEqual(fourth, fourth12);
    assert.equal(predictedDerivative(x, 1, 3, 3), 240570n);
  }
}

let checked = 0;
const collisions = [];
for (let span = 6; span <= 12; span++) {
  const seen = new Map();
  for (const u of templates(7, span)) {
    const reversed = u.toReversed().map(x => span - x);
    const firstDifferent = u.findIndex((x, i) => x !== reversed[i]);
    if (firstDifferent >= 0 && u[firstDifferent] > reversed[firstDifferent]) continue;
    const key = distances(u, (x, y) => x - y).sort((a, b) => a - b).join(',');
    if (seen.has(key)) collisions.push([span, u, seen.get(key)]);
    else seen.set(key, u);
    checked++;
  }
}
assert.equal(collisions[0][0], 12);
assert.equal(collisions.length, 2);
console.log({ derivativeChecks, familyChecks: 25, checked, firstHomometricSpan: 12, pairsAtSpan12: collisions.length });
