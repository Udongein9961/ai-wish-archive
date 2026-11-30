import assert from 'node:assert/strict';
import { statistics } from './coloring-weight-taylor.mjs';

const powers = Array.from({ length: 120 }, (_, i) => (-3n) ** BigInt(i));
const colors = [0, 1, 2, 3];

function toggleHeights(positions) {
  const gaps = positions.slice(1).map((point, i) => point - positions[i]);
  let height = gaps.reduce((sum, gap, i) => sum + (i % 2 ? gap : 0), 0);
  const heights = [height];
  for (const [i, gap] of gaps.entries()) {
    height += i % 2 === 0 ? gap : -gap;
    heights.push(height);
  }
  return heights;
}

function intrinsic(heights, scale) {
  let total = 0n;
  let signed = 0n;
  for (const [i, height] of heights.entries()) {
    const monomial = powers[scale - height];
    total += monomial;
    signed += i % 2 === 0 ? monomial : -monomial;
  }
  return [3n * total, 4n * signed];
}

function boundary(heights, scale, extra, left) {
  return 2n * (powers[scale - heights[0] - left] +
    powers[scale - heights.at(-1) - extra + left]);
}

function oddAdmissible(root) {
  return root >= -1n && root % 2n !== 0n;
}

function affineRoot(slope, constant) {
  if (slope === 0n) {
    assert.notEqual(constant, 0n, 'coincidence for all admissible leaf counts');
    return null;
  }
  if (constant % slope !== 0n) return null;
  const root = -constant / slope;
  return oddAdmissible(root) ? root : null;
}

function multiply(a, b) {
  return a.map((_, i) => a.slice(0, i + 1).reduce((sum, x, j) => sum + x * b[i - j], 0n));
}

function add(a, b) {
  return a.map((n, i) => n + b[i]);
}

function choose(n, j) {
  let result = 1n;
  for (let i = 0n; i < BigInt(j); i++) result = result * (n - i) / (i + 1n);
  return result;
}

const colorJets = colors.map(c => Array.from({ length: 5 }, (_, j) =>
  choose(BigInt(c), j) * 3n ** BigInt(j)));
const one = [1n, 0n, 0n, 0n, 0n];
const leafPowers = colors.map((c) => {
  const leaf = colors.filter(color => color !== c).map(i => colorJets[i]).reduce(add).map(x => {
    assert.equal(x % 3n, 0n);
    return x / 3n;
  });
  leaf[0] -= 1n;
  const powers = [one];
  for (let j = 1; j <= 4; j++) powers.push(multiply(powers[j - 1], leaf));
  return powers;
});

// Coefficients of P4(1+3x) / 3^(number of leaves), truncated through x^4.
function normalizedJet(length, positions, left, delta) {
  const marks = new Set(positions.map(i => i + left));
  const weights = [3n, 3n + delta].map(leaves => colors.map(c => multiply(colorJets[c],
    leafPowers[c].map((row, i) => row.map(x => x * choose(leaves, i))).reduce(add))));
  let current;
  for (let i = 0; i < length; i++) {
    const previous = current;
    current = weights[Number(marks.has(i))].map((weight, c) => previous
      ? multiply(weight, previous.filter((_, j) => j !== c).reduce(add))
      : weight);
  }
  return current.reduce(add);
}

function* templates(span, points = [0], marks = 7) {
  if (points.length === marks - 1) {
    yield [...points, span];
    return;
  }
  const limit = span - (marks - points.length - 1);
  for (let i = points.at(-1) + 1; i <= limit; i++) {
    yield* templates(span, [...points, i], marks);
  }
}

function energy(positions, span) {
  let value = 0n;
  for (let i = 0; i < positions.length; i++) {
    for (let j = i + 1; j < positions.length; j++) {
      value += powers[span - positions[j] + positions[i]];
    }
  }
  return value;
}

let derivativeChecks = 0;
for (const count of [1, 3, 5, 7, 9]) {
  for (const gap of [1, 2, 3, 4]) {
    const positions = Array.from({ length: count }, (_, i) => i * gap + i % 2);
    if (new Set(positions).size !== count) continue;
    const span = positions.at(-1);
    const h = toggleHeights(positions);
    for (const extra of [0, 1, 3, 5]) {
      const scale = span + extra;
      for (let left = 0; left <= extra; left++) {
        const length = span + 1 + extra;
        const [slope, offset] = intrinsic(h, scale);
        for (const part of [3, 5, 7, 9]) {
          const marks = new Set(positions.map(i => i + left));
          const parts = Array.from({ length }, (_, i) => marks.has(i) ? part : 4);
          const { taylor } = statistics(parts, -1n);
          assert.equal(taylor[0], 0n);
          const sign = (-1n) ** BigInt(length - count + scale);
          assert.equal(taylor[1], -2n * sign * (BigInt(part - 4) * slope +
            offset + boundary(h, scale, extra, left)));
          derivativeChecks++;
        }
      }
    }
  }
}

const maxSpan = 50;
let tested = 0;
let sameEnergy = 0;
let derivativeTies = 0;
let maxDelta = 0n;
let firstTie;
for (let span = 6; span <= maxSpan; span++) {
  const groups = new Map();
  for (const x of templates(span)) {
    const reverse = x.toReversed().map(i => span - i);
    const index = x.findIndex((i, j) => i !== reverse[j]);
    if (index >= 0 && x[index] > reverse[index]) continue;
    const key = energy(x, span);
    const bucket = groups.get(key) ?? [];
    for (const y of bucket) {
      sameEnergy++;
      const hx = toggleHeights(x);
      const hy = toggleHeights(y);
      const maxHeight = Math.max(...hx, ...hy);
      const [slopeX, constantX] = intrinsic(hx, maxHeight);
      const [slopeY, constantY] = intrinsic(hy, maxHeight);
      const slope = slopeX - slopeY;
      const constant = constantX - constantY;
      assert.equal(affineRoot(slope, constant), null, 'intrinsic collision');
      for (let extra = 0; extra <= 2 * maxHeight - span; extra++) {
        const minLeftX = Math.max(0, hx.at(-1) + extra - maxHeight);
        const maxLeftX = Math.min(extra, maxHeight - hx[0]);
        const minLeftY = Math.max(0, hy.at(-1) + extra - maxHeight);
        const maxLeftY = Math.min(extra, maxHeight - hy[0]);
        for (let leftX = minLeftX; leftX <= maxLeftX; leftX++) {
          for (let leftY = minLeftY; leftY <= maxLeftY; leftY++) {
            const dx = boundary(hx, maxHeight, extra, leftX);
            const dy = boundary(hy, maxHeight, extra, leftY);
            const delta = affineRoot(slope, constant + dx - dy);
            if (delta === null) continue;
            const length = span + 1 + extra;
            const jetX = normalizedJet(length, x, leftX, delta);
            const jetY = normalizedJet(length, y, leftY, delta);
            assert.deepEqual(jetX.slice(0, 4), jetY.slice(0, 4));
            assert.notEqual(jetX[4], jetY[4], 'fourth-jet collision');
            derivativeTies++;
            if (delta > maxDelta) maxDelta = delta;
            firstTie ??= { x, y, extra, leftX, leftY, delta: String(delta) };
          }
        }
      }
    }
    bucket.push(x);
    groups.set(key, bucket);
    tested++;
  }
}
console.log({ maxSpan, tested, sameEnergy, derivativeChecks, derivativeTies, maxDelta: String(maxDelta), firstTie });
