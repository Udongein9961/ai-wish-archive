import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import { invertDistanceValue, mirrorPrefix, rootDigits, scaledDistanceValue } from './negative-three-shape-inversion.mjs';

function fullMirrorCounts(points) {
  const H = points.at(-1), positions = new Set(points);
  return Array.from({ length: Math.floor(H / 2) + 1 }, (_, i) =>
    Number(positions.has(i)) + Number(positions.has(H - i)));
}

function readFirstTwo(H, value) {
  const first = mirrorPrefix(H, value).firstAsymmetric;
  if (first === null) return { first, second: null, pairedCounts: rootDigits(4n * value, Math.floor(H / 2)) };
  const digits = rootDigits(4n * value + (-3n) ** BigInt(2 * first), Math.floor(H / 2));
  const second = digits.indexOf(1, first + 1);
  if (second < 0) return { first, second: null, pairedCounts: digits };
  return { first, second, pairedCounts: digits.slice(0, first + second) };
}

let prefixChecks = 0;
for (let H = 1; H <= 13; H++) for (let mask = 0; mask < 2 ** (H - 1); mask++) {
  const marks = [0];
  for (let i = 1; i < H; i++) if (mask & (1 << (i - 1))) marks.push(i);
  marks.push(H);
  const full = fullMirrorCounts(marks);
  const [first = null, second = null] = full.flatMap((a, i) => a === 1 ? [i] : []);
  const read = readFirstTwo(H, scaledDistanceValue(marks));
  assert.equal(read.first, first);
  assert.equal(read.second, second);
  assert.deepEqual(read.pairedCounts, full.slice(0, read.pairedCounts.length));
  prefixChecks++;
}

const category = count => count % 2 !== 0 ? 0 : count % 4 === 0 ? 1 : 2;
function selectBand(points, begin, end) {
  const H = points.at(-1), counts = [0, 0, 0];
  for (let i = begin; i < end; i++) {
    counts[category(points.filter(x => x <= i).length)]++;
    counts[category(points.filter(x => x >= H - i).length)]++;
  }
  return counts;
}

function forcedBandDelta(points) {
  const counts = fullMirrorCounts(points);
  const [j, e, third] = counts.flatMap((a, i) => a === 1 ? [i] : []);
  assert(j >= 1 && e > j && third === undefined);
  const k = j + e;
  assert(k < Math.floor(points.at(-1) / 2));
  let q = 0;
  const frequency = [0, 0, 0, 0];
  for (let i = 0; i < k; i++) {
    if (counts[i] === 2) q++;
    if (i >= e) frequency[q % 4]++;
  }
  const even = frequency[0] + frequency[2];
  const direction = points.includes(j) === points.includes(e) ? 1 : -1;
  return [2 * (frequency[1] + frequency[3] - even), even - 2 * frequency[3],
    even - 2 * frequency[1]].map(n => direction * n);
}

const examples = [
  { points: [0, 6, 15, 27, 44, 56, 94, 100], expected: [-30, 15, 15], remaining: 16 },
  { points: [0, 15, 32, 39, 48, 52, 61, 100], expected: [-2, 8, -6], remaining: 6 },
];
let bandChecks = 0, actualValues = 0;
for (const { points, expected, remaining } of examples) for (const scale of [1, 2, 5]) {
  for (const reverse of [false, true]) {
    const H = scale * points.at(-1);
    const x = points.map(v => reverse ? H - scale * v : scale * v).sort((a, b) => a - b);
    const [j, e] = fullMirrorCounts(x).flatMap((a, i) => a === 1 ? [i] : []);
    const y = x.map(v => v === e || v === H - e ? H - v : v).sort((a, b) => a - b);
    const k = j + e;
    assert.equal(H - 2 * k, scale * remaining);
    const delta = forcedBandDelta(x);
    assert.deepEqual(delta, expected.map(n => scale * n));
    assert.deepEqual(selectBand(x, e, k).map((n, i) => n - selectBand(y, e, k)[i]), delta);
    assert(Math.max(...delta.map(Math.abs)) > H - 2 * k);
    assert.equal(invertDistanceValue(H, x.length, scaledDistanceValue(x)).length, 1);
    bandChecks++;
  }
  // Independently check the two unit-root readings on the actual trees at scale one.
  if (scale === 1) for (const r of [3, 5]) for (const [L, R] of [[0, 0], [1, 4]]) {
    const H = points.at(-1), marks = new Set(points.map(p => p + L));
    const parts = Array.from({ length: H + L + R + 1 }, (_, i) => marks.has(i) ? r : 4);
    const buckets = [0n, 0n, 0n, 0n];
    for (const [i, c] of specialization(parts).entries()) buckets[i % 4] += c;
    const gaps = points.slice(1).map((p, i) => p - points[i]);
    const o = gaps.filter((_, i) => i % 2 === 0).reduce((sum, n) => sum + n, 0);
    assert.equal(buckets[0] - buckets[1] + buckets[2] - buckets[3], -4n * (-3n) ** BigInt(H + L + R - o));
    assert.equal(buckets[1] - buckets[3], 0n);
    assert.equal(buckets[0] - buckets[2], -4n * (-3n) ** BigInt(gaps[3] + L + R));
    actualValues++;
  }
}

console.log({ prefixChecks, bandChecks, actualValues });
