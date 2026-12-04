import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';

const power = n => (-3n) ** BigInt(n);

function* coefficientVectors(length, total, prefix = []) {
  if (length === 1) yield [...prefix, total];
  else for (let c = 0; c <= total; c++) yield* coefficientVectors(length - 1, total - c, [...prefix, c]);
}

let testedVectors = 0, validRepresentations = 0;
for (const [weights, diagonal] of [[[4, 4], 5], [[2, 1], 3], [[4, 2], 2], [[1, 2], 0]]) {
  const target = BigInt(weights[0]) + BigInt(weights[1]) * power(4) + BigInt(diagonal) * power(8);
  const total = weights[0] + weights[1] + diagonal;
  const expected = new Set();
  for (const a of [false, true]) for (const b of [false, true]) {
    const candidate = Array(9).fill(0);
    candidate[8] = diagonal;
    for (const [w, expand, i] of [[weights[0], a, 0], [weights[1], b, 4]]) {
      if (w === 4 && expand) candidate.splice(i, 3, 1, 2, 1);
      else candidate[i] = w;
    }
    expected.add(candidate.join());
  }
  const actual = new Set();
  for (const vector of coefficientVectors(9, total)) {
    testedVectors++;
    const value = vector.reduceRight((sum, coefficient) => -3n * sum + BigInt(coefficient), 0n);
    if (value === target) actual.add(vector.join());
  }
  assert.deepEqual(actual, expected);
  validRepresentations += actual.size;
}

function* signedVectors(length, prefix = []) {
  if (prefix.length === length) yield prefix;
  else for (let c = -3; c <= 3; c++) yield* signedVectors(length, [...prefix, c]);
}

function balance(coefficients) {
  const digits = coefficients.slice();
  for (let i = 0; i < digits.length; i++) {
    const c = digits[i];
    const digit = ((c + 1) % 3 + 3) % 3 - 1;
    const carry = (digit - c) / 3;
    digits[i] = digit;
    if (carry !== 0) digits[i + 1] = (digits[i + 1] ?? 0) + carry;
  }
  while (digits.at(-1) === 0) digits.pop();
  return digits;
}

const atNegativeThree = row => row.reduceRight((sum, c) => -3n * sum + BigInt(c), 0n);
const absoluteMass = row => row.reduce((sum, c) => sum + Math.abs(c), 0);
let signedChecks = 0;
for (const raw of signedVectors(5)) {
  const digits = balance(raw);
  assert.equal(atNegativeThree(digits), atNegativeThree(raw));
  assert(digits.every(c => -1 <= c && c <= 1));
  assert(absoluteMass(digits) <= absoluteMass(raw));
  const adjacentEqual = digits.some((digit, i) => digit !== 0 && digits[i + 1] === digit);
  if (!adjacentEqual && absoluteMass(digits) === absoluteMass(raw)) {
    assert(raw.every((c, i) => c === (digits[i] ?? 0)));
  }
  signedChecks++;
}

const modelX = [[0, 0], [1, 0], [-2, 1], [-2, 2], [0, 2], [-1, 3]];
const modelY = [[0, 0], [1, 0], [2, 1], [1, 2], [-1, 2], [-1, 3]];
const edges = modelX.flatMap((_, i) => modelX.slice(i + 1).map((_, j) => [i, i + j + 1]));
function edgeForm(points, [i, j]) {
  let [a, b] = points[j].map((coefficient, k) => coefficient - points[i][k]);
  if (a < 0 || (a === 0 && b < 0)) [a, b] = [-a, -b];
  return `${a},${b}`;
}
const otherEdges = new Map(edges.map(edge => [edgeForm(modelY, edge), edge]));
assert.equal(otherEdges.size, 15);
const matchedEdges = edges.map(edge => [edge, otherEdges.get(edgeForm(modelX, edge))]);
assert.equal(new Set(matchedEdges.map(([, edge]) => edge.join())).size, 15);
const labeledHomometries = [];
const logWeight = (mask, [i, j]) => (mask >> i & 1) + (mask >> j & 1);
for (let x = 0; x < 64; x++) for (let y = 0; y < 64; y++) {
  if (matchedEdges.every(([first, second]) => logWeight(x, first) === logWeight(y, second))) {
    labeledHomometries.push([x, y]);
  }
}
assert.deepEqual(labeledHomometries, [[0, 0], [63, 63]]);

function moments(parts) {
  const order = parts.reduce((sum, part) => sum + part, 0);
  return specialization(parts).reduce((row, coefficient, i) => {
    const centered = BigInt(2 * i - 3 * order) ** 2n;
    row.count += coefficient;
    row.second += coefficient * centered;
    row.fourth += coefficient * centered * centered;
    return row;
  }, { count: 0n, second: 0n, fourth: 0n });
}

const patterns = [[0], [0, 2], [0, 1, 4], [0, 1, 3, 7], [0, 1, 2, 6, 8]];
function boundary(positions, weights, left, right, scale) {
  const H = positions.at(-1);
  const reflected = positions.toReversed().map(x => H - x);
  function term(points, weights, margin) {
    let prefix = 0n;
    return points.reduce((sum, point, i) => {
      const d = BigInt(weights[i]);
      const coefficient = d * (6n * (d + 2n * prefix) - 19n);
      prefix += d;
      return sum + coefficient * power(scale - margin - 1 - point);
    }, 0n);
  }
  return term(positions, weights, left) + term(reflected, weights.toReversed(), right);
}

let varianceChecks = 0, placementChecks = 0;
for (const palette of [[1, 2], [-1, 1]]) for (const arrangement of patterns) for (let mask = 0; mask < 2 ** arrangement.length; mask++) {
  const weights = arrangement.map((_, i) => palette[mask >> i & 1]);
  const D = weights.reduce((sum, d) => sum + d, 0);
  const H = arrangement.at(-1), extra = 5, length = H + extra + 1;
  const scale = length + 1;
  let T = BigInt(weights.filter(x => x !== 1).length) * power(H);
  for (const [i, a] of arrangement.entries()) for (let j = i + 1; j < arrangement.length; j++) {
    T += BigInt(weights[i] * weights[j]) * power(H - arrangement[j] + a);
  }
  const results = [];
  for (const left of [0, 1, 3, 5]) {
    const parts = Array(length).fill(4);
    arrangement.forEach((position, i) => { parts[left + position] += weights[i]; });
    const row = moments(parts);
    assert.equal(9n * row.second * power(H), 5n * row.count * (BigInt(8 * (3 * length + D) + D) * power(H) + 2n * T));
    varianceChecks++;
    results.push([row, boundary(arrangement, weights, left, extra - left, scale)]);
  }
  const [a, valueA] = results[0];
  for (const [b, valueB] of results.slice(1)) {
    assert.equal(a.count, b.count);
    assert.equal(9n * power(scale) * (a.fourth - b.fourth), 16n * a.count * (valueA - valueB));
    placementChecks++;
  }
}

console.log({ testedVectors, validRepresentations, signedChecks, labeledPairs: 4096, varianceChecks, placementChecks });
