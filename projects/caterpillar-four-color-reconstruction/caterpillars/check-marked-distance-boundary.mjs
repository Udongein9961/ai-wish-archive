import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';

const X = [0, 1, 4, 5, 6, 10, 11, 13];
const Y = [0, 1, 2, 3, 4, 7, 10, 13];
const powers = Array.from({ length: 40 }, (_, i) => (-3n) ** BigInt(i));

function distanceCounts(points) {
  const counts = Array(points.at(-1) + 1).fill(0);
  for (let i = 0; i < points.length; i++) {
    for (let j = i + 1; j < points.length; j++) counts[points[j] - points[i]]++;
  }
  return counts;
}

function signature(points) {
  const span = points.at(-1);
  let value = 0n;
  for (let i = 0; i < points.length; i++) {
    for (let j = i + 1; j < points.length; j++) value += powers[span - points[j] + points[i]];
  }
  return value;
}

const countsY = distanceCounts(Y);
assert.deepEqual(distanceCounts(X).map((count, i) => count - countsY[i]),
  [0, 0, -1, -3, 1, 3, 0, 0, 0, 0, 0, 0, 0, 0]);
assert.equal(signature(X), signature(Y));
for (const points of [X, Y]) {
  assert.equal(points.reduce((sum, point, i) => sum + (i % 2 === 0 ? -point : point), 0), 8);
}

for (const part of [3, 5, 7]) {
  const full = (t) => specialization(Array.from({ length: 14 }, (_, i) => t.includes(i) ? part : 4));
  const p = full(X);
  const r = full(Y);
  const order = 56 + 8 * (part - 4);
  const atMinusOne = (p) => p.reduce((sum, value, i) => sum + (i % 2 === 0 ? value : -value), 0n);
  const moment = (p, k) => p.reduce((sum, value, i) => sum + value * BigInt(2*i - 3*order) ** k, 0n);
  assert.equal(atMinusOne(p), 972n);
  assert.equal(atMinusOne(r), 972n);
  assert.equal(moment(p, 2n), moment(r, 2n));
  assert.notEqual(moment(p, 4n), moment(r, 4n));
  if (part === 3) assert.deepEqual([p[22], r[22]], [2024n, 2060n]);
}

function* templates(t, span, points = [0]) {
  if (points.length === t - 1) {
    yield [...points, span];
    return;
  }
  for (let v = points.at(-1) + 1; v <= span - (t - points.length - 1); v++) {
    yield* templates(t, span, [...points, v]);
  }
}

for (const [marks, maxSpan, firstCarry] of [[7, 39, null], [8, 13, 13]]) {
  let checked = 0;
  let equalSignature = 0;
  let firstDifferentDistances = null;
  for (let span = marks - 1; span <= maxSpan; span++) {
    const seen = new Map();
    for (const candidate of templates(marks, span)) {
      const reversed = candidate.toReversed().map((point) => span - point);
      const difference = candidate.findIndex((point, i) => point !== reversed[i]);
      if (difference >= 0 && candidate[difference] > reversed[difference]) continue;
      const value = signature(candidate);
      const previous = seen.get(value);
      if (previous) {
        equalSignature++;
        if (distanceCounts(candidate).join() !== distanceCounts(previous).join()) {
          firstDifferentDistances ??= span;
        }
      } else {
        seen.set(value, candidate);
      }
      checked++;
    }
  }
  assert.equal(firstDifferentDistances, firstCarry);
  console.log({ marks, maxSpan, checked, equalSignature, firstDifferentDistances });
}
