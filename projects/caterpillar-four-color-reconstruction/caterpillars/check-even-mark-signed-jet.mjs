import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';

const power = (n) => (-3n) ** BigInt(n);

function walk(parts, markers) {
  let odd = false;
  let u = 0;
  let v = 0;
  return parts.map((part, i) => {
    const row = { u, v, a: 2n * BigInt(part), b: 3n * BigInt(part) - 4n };
    if (markers ? markers.has(i) : part % 2 !== 0) odd = !odd;
    u += odd ? -1 : 1;
    v += odd ? 0 : 1;
    return row;
  });
}

function pairSum(rows, scale) {
  let result = 0n;
  for (const [i, first] of rows.entries()) {
    for (let j = i + 1; j < rows.length; j++) {
      const second = rows[j];
      result += first.a * second.a * power(scale - second.v + first.v) +
        first.b * second.b * power(scale - second.u + first.u);
    }
  }
  return result;
}

function verify(parts) {
  const poly = specialization(parts);
  const order = parts.reduce((sum, value) => sum + value, 0);
  let value = 0n;
  let derivative = 0n;
  for (const [i, coefficient] of poly.entries()) {
    const term = i % 2 === 0 ? coefficient : -coefficient;
    value += term;
    derivative += term * BigInt(2*i - 3*order) ** 2n;
  }
  const rows = walk(parts);
  const plusEdges = rows.at(-1).v;
  assert.equal(value, 4n * (-1n) ** BigInt(order - 1 - plusEdges) * 3n ** BigInt(plusEdges));
  const diagonal = rows.reduce((sum, { a, b }) => sum + a*a + b*b - 4n*a + 8n, 0n);
  const scale = parts.length - 1;
  assert.equal(derivative * power(scale), value * (diagonal * power(scale) + 2n * pairSum(rows, scale)));
}

let exactChecks = 0;
const partsPool = [1, 2, 3, 4, 5, 6, 7];
let randomState = 20261129;
function nextIndex(max) {
  randomState = (Math.imul(1664525, randomState) + 1013904223) >>> 0;
  return (randomState >>> 12) % max;
}
for (let length = 1; length <= 14; length++) {
  for (let trial = 0; trial < 40; trial++) {
    const parts = Array.from({ length }, (_, i) =>
      i === 0 || i === length - 1 ? 2 + nextIndex(6) : partsPool[nextIndex(partsPool.length)]);
    if (parts.filter(part => part % 2 !== 0).length % 2 !== 0) parts[0]++;
    verify(parts);
    exactChecks++;
  }
}

function centerTerms(positions, delta, scale) {
  const length = positions.at(-1) + 1;
  const marks = new Set(positions);
  const rows = walk(Array.from({ length }, (_, i) => marks.has(i) ? 4 + delta : 4), marks);
  const end = rows.at(-1);
  let left = 0n;
  let right = 0n;
  for (const { u, v, a, b } of rows) {
    left += a * power(scale - v) + b * power(scale - u);
    right += a * power(scale - end.v + v) + b * power(scale - end.u + u);
  }
  return [pairSum(rows, scale) - 2n * (left + right), 2n * left, 2n * right];
}

const examples = [
  [[0, 1, 4, 5, 6, 10, 11, 13], [0, 1, 2, 3, 4, 7, 10, 13]],
  [[0, 1, 2, 7, 8, 13, 15, 20], [0, 1, 2, 5, 6, 10, 12, 20]],
];
const table = [
  [23652, 56296, 22736, -3021, -5404, 29913, 56892],
  [23652, 56296, 22736, -5913, -12716, 32805, 64204],
  [-1227636, -4115544, -3225824, -231093, -248848, -430839, -1026512],
  [-3682908, -12346632, -9677472, -12848151, -32845208, 10862355, 29019128],
];

function gcd(a, b) {
  while (b !== 0n) [a, b] = [b, a % b];
  return a < 0n ? -a : a;
}

let placementChecks = 0;
let tableRow = 0;
for (const [x, y] of examples) {
  const H = x.at(-1);
  for (const other of [y, y.toReversed().map(u => H-u)]) {
    const scale = H + 2;
    const differences = [0, 1, 2].map((delta) => {
      const cx = centerTerms(x, delta, scale);
      const cy = centerTerms(other, delta, scale);
      return cx.map((value, i) => value - cy[i]);
    });
    const [constant, middle, end] = differences;
    const quadratic = constant.map((value, i) => (end[i] - 2n * middle[i] + value) / 2n);
    const linear = constant.map((value, i) => middle[i] - value - quadratic[i]);
    const coeffs = [quadratic[0], linear[0], constant[0], linear[1], constant[1], linear[2], constant[2]];
    assert.equal(quadratic[1], 0n);
    assert.equal(quadratic[2], 0n);
    const divisor = coeffs.reduce(gcd, 0n);
    assert.deepEqual(coeffs.map(value => value / divisor), table[tableRow].map(BigInt));
    tableRow++;
    for (const delta of [-1, 1, 3, 5, 7, 17]) {
      const parts = (marks, l, r) => {
        const set = new Set(marks.map(u => u + l));
        return Array.from({ length: H + 1 + l + r }, (_, i) => set.has(i) ? 4 + delta : 4);
      };
      const [c, a, b] = centerTerms(x, delta, scale).map((value, i) => value - centerTerms(other, delta, scale)[i]);
      for (let left = 0; left <= 5; left++) {
        for (let right = 0; right <= 5; right++) {
          const scale = H + Math.max(left, right) + 2;
          const maximum = Math.max(left, right);
          const value = pairSum(walk(parts(x, left, right)), scale) -
            pairSum(walk(parts(other, left, right)), scale);
          assert.equal(value, c * power(maximum) + a * power(maximum-left) + b * power(maximum-right));
          assert.notEqual(value, 0n);
          placementChecks++;
        }
      }
    }
  }
}

console.log({ exactChecks, tableRows: tableRow, placementChecks });
