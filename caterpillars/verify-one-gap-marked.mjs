import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';

const powers = Array.from({ length: 373 }, (_, i) => (-3n) ** BigInt(i));
function energy(points) {
  const span = points.at(-1);
  let sum = 0n;
  for (let i = 0; i < points.length; i++) {
    for (let j = i + 1; j < points.length; j++) sum += powers[span - points[j] + points[i]];
  }
  return sum;
}

let fivePointChecks = 0;
for (let span = 4; span <= 80; span++) {
  const seen = new Set();
  for (let a = 1; a < span - 2; a++) {
    for (let b = a + 1; b < span - 1; b++) {
      for (let c = b + 1; c < span; c++) {
        if (a > span - c || (a === span - c && b > span - b)) continue;
        const signature = energy([0, a, b, c, span]);
        assert(!seen.has(signature));
        seen.add(signature);
        fivePointChecks++;
      }
    }
  }
}

let oneGapChecks = 0;
for (let t = 4; t <= 32; t++) {
  const seen = new Set();
  for (let s = 1; s <= 12; s++) {
    for (let g = 1; g <= 12; g++) {
      const span = (t - 2) * s + g;
      for (let j = 1; j <= (g === s ? 1 : Math.floor(t / 2)); j++) {
        const points = Array.from({ length: t }, (_, i) => i * s + (i >= j ? g - s : 0));
        const signature = `${span},${energy(points)}`;
        assert(!seen.has(signature));
        seen.add(signature);
        oneGapChecks++;
      }
    }
  }
}

function gcd(a, b) {
  while (b !== 0) [a, b] = [b, a % b];
  return a;
}

function rational(a, b) {
  if (b < 0) [a, b] = [-a, -b];
  const divisor = gcd(Math.abs(a), b);
  return [a / divisor, b / divisor];
}

const compare = ([a, b], [c, d]) => a * d - b * c;
const valueNumerator = ([a, b], [c, d]) => a * d + b * c;
const X = [[0, 0], [1, 0], [-2, 1], [-2, 2], [0, 2], [-1, 3]];
const Y = [[0, 0], [1, 0], [2, 1], [1, 2], [-1, 2], [-1, 3]];
const breakpoints = new Map();
for (const shapes of [X, Y]) {
  for (let i = 0; i < shapes.length; i++) {
    for (let j = i + 1; j < shapes.length; j++) {
      if (shapes[i][1] === shapes[j][1]) continue;
      const p = rational(shapes[j][0] - shapes[i][0], shapes[i][1] - shapes[j][1]);
      breakpoints.set(p.join('/'), p);
    }
  }
}

function pairedGaps(items, sample) {
  const sorted = items.slice().sort((a, b) => valueNumerator(a, sample) - valueNumerator(b, sample));
  return [0, 1].map(c => sorted.reduce((sum, item, i) => sum + (i % 2 ? item[c] : -item[c]), 0));
}

const cuts = [...breakpoints.values()].sort(compare);
const affinePieces = [];
for (let i = 0; i <= cuts.length; i++) {
  const left = cuts[i - 1], right = cuts[i];
  const sample = left && right
    ? rational(left[0] * right[1] + right[0] * left[1], 2 * left[1] * right[1])
    : left ? [left[0] + left[1], left[1]] : [right[0] - right[1], right[1]];
  const a = pairedGaps(X, sample), b = pairedGaps(Y, sample);
  const line = a.map((x, j) => x - b[j]);
  assert(line[0] !== 0 || line[1] !== 0);
  if (line[1] !== 0) {
    const root = rational(-line[0], line[1]);
    assert((left && compare(root, left) <= 0) || (right && compare(root, right) >= 0));
  }
  if (affinePieces.length === 0 || line.join() !== affinePieces.at(-1).join()) affinePieces.push(line);
}
assert.deepEqual(affinePieces, [[-4, 0], [4, 4], [0, -4], [-4, 8], [4, -4], [-8, 4], [4, 0]]);

function moments(parts) {
  const poly = specialization(parts);
  const n = parts.reduce((sum, part) => sum + part, 0);
  let total = 0n, second = 0n, fourth = 0n;
  for (let k = 0; k < poly.length; k++) {
    const centered = BigInt(2 * k - 3 * n), squared = centered ** 2n;
    total += poly[k];
    second += poly[k] * squared;
    fourth += poly[k] * squared ** 2n;
  }
  return { n, total, second, fourth, valueMinusOne: poly.reduce((sum, c, k) => sum + (k % 2 ? -c : c), 0n) };
}

function buildParts(points, tail, start, mark) {
  const parts = Array(points.at(-1) + 1 + tail).fill(4);
  for (const pos of points) parts[pos + start] = mark;
  return parts;
}

let translationChecks = 0, rootChecks = 0;
for (const points of [[0, 1, 4, 10, 12, 17], [0, 1, 8, 11, 13, 17],
  [0, 2, 4, 6, 7, 9, 11, 13], [0, 2, 4, 6, 11, 13, 15, 17],
  Array.from({ length: 9 }, (_, i) => i * 2)]) {
  const t = points.length, span = points.at(-1);
  for (const r of [3, 5, 7]) {
    const d = BigInt(r - 4);
    const tail = 7, length = span + 1 + tail;
    const scale = 3n ** BigInt(length);
    const seen = new Map();
    for (let L = 0; L <= tail; L++) {
      const parts = buildParts(points, tail, L, r);
      const m = moments(parts);
      const normalizedEnergy = energy(points) * (-3n) ** BigInt(length - span);
      const positiveScaleEnergy = length % 2 === 0 ? normalizedEnergy : -normalizedEnergy;
      assert.equal(9n * scale * m.second,
        5n * m.total * (8n * BigInt(m.n - length) * scale + d ** 2n * (BigInt(t) * scale + 2n * positiveScaleEnergy)));
      const canonical = [parts.join(','), parts.toReversed().join(',')].sort()[0];
      if (seen.has(m.fourth)) assert.equal(seen.get(m.fourth), canonical);
      seen.set(m.fourth, canonical);
      translationChecks++;
      if (t % 2 === 0) {
        const o = points.reduce((sum, p, i) => sum + (i % 2 ? p : -p), 0);
        assert.equal(m.valueMinusOne, 4n * (-1n) ** BigInt(length - t + o) * 3n ** BigInt(length - 1 - o));
        rootChecks++;
      }
    }
  }
}

console.log(JSON.stringify({ fivePointChecks, oneGapChecks, affineIntervals: cuts.length + 1,
  translationChecks, rootChecks }));
