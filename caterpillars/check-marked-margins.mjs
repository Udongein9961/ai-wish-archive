import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';

function moment(length, positions, left, part) {
  const marks = new Set(positions.map(u => u + left));
  const order = 4 * length + (part - 4) * marks.size;
  const row = specialization(Array.from({ length }, (_, i) => marks.has(i) ? part : 4));
  return row.reduce((out, coefficient, i) => {
    const square = BigInt(2 * i - 3 * order) ** 2n;
    out.count += coefficient;
    out.second += coefficient * square;
    out.fourth += coefficient * square * square;
    return out;
  }, { count: 0n, second: 0n, fourth: 0n });
}

function shapePolynomials(positions) {
  const span = positions.at(-1);
  const four = Array(span + 1).fill(0n);
  const three = Array(span + 1).fill(0n);
  const pair = Array(span + 1).fill(0n);
  for (const a of positions) {
    for (const b of positions) {
      const distance = Math.abs(a - b);
      pair[distance] += BigInt(2 * distance + 1);
      for (const c of positions) {
        three[Math.max(a, b, c) - Math.min(a, b, c)] += 1n;
        for (const d of positions) {
          const [u, v, w, x] = [a, b, c, d].sort((i, j) => i - j);
          four[v - u + x - w] += 25n;
          four[x - u] += 16n;
        }
      }
    }
  }
  return { four, three, pair };
}

function positionPolynomials(positions, left, right, delta) {
  const span = positions.at(-1);
  const coefficients = Array(span + Math.max(left, right) + 2).fill(0n);
  for (const [i, u] of positions.entries()) {
    const lambda = 6n * delta * BigInt(2*i + 1) - 19n;
    coefficients[left + 1 + u] += lambda;
    coefficients[right + 1 + span - positions[positions.length - 1 - i]] += lambda;
  }
  return coefficients;
}

const evaluate = (row, powers, scale) =>
  row.reduce((sum, coefficient, i) => sum + coefficient * powers[scale - i], 0n);

function scaledTerms(positions, left, right, delta, powers, scale) {
  const { four, three, pair } = shapePolynomials(positions);
  const boundary = positionPolynomials(positions, left, right, delta);
  return 144n * evaluate(boundary, powers, scale) + delta ** 3n * evaluate(four, powers, scale) -
    384n * delta ** 2n * evaluate(three, powers, scale) - 576n * delta * evaluate(pair, powers, scale);
}

let exactChecks = 0;
function verify(x, y, extra, leftX, leftY, part) {
  const span = x.at(-1);
  assert.equal(y.at(-1), span);
  const length = span + 1 + extra;
  const powers = Array.from({ length: length + 4 }, (_, i) => (-3n) ** BigInt(i));
  const scale = length + 3;
  const mx = moment(length, x, leftX, part);
  const my = moment(length, y, leftY, part);
  assert.equal(mx.count, my.count);
  assert.equal(mx.second, my.second);
  const delta = BigInt(part - 4);
  const first = scaledTerms(x, leftX, extra - leftX, delta, powers, scale);
  const second = scaledTerms(y, leftY, extra - leftY, delta, powers, scale);
  assert.equal(delta * mx.count * (first - second), 81n * (mx.fourth - my.fourth) * powers[scale]);
  exactChecks++;
}

let homometricBounds = 0;
for (let span = 12; span <= 31; span++) {
  const x = [0, 1, 5, span - 6, span - 5, span - 3, span];
  const y = [0, 1, 3, 6, span - 5, span - 4, span];
  const sx = new Set(x);
  const sy = new Set(y);
  const differing = x.filter(u => !sy.has(u)).concat(y.filter(u => !sx.has(u)));
  const minimum = Math.min(...differing);
  const maximum = Math.max(...differing);
  assert.equal(span - minimum, maximum);
  const a = shapePolynomials(x);
  const b = shapePolynomials(y);
  assert.deepEqual(a.pair, b.pair);
  assert.deepEqual(a.four.slice(maximum + 1), b.four.slice(maximum + 1));
  assert.deepEqual(a.three.slice(maximum + 1), b.three.slice(maximum + 1));
  homometricBounds++;
  for (const part of [3, 5, 7]) {
    verify(x, y, 3, 0, 0, part);
    verify(x, y, 3, 1, 3, part);
  }
}

const x = [0, 1, 4, 5, 6, 10, 11, 13];
const y = [0, 1, 2, 3, 4, 7, 10, 13];
for (const part of [3, 5, 7, 11]) {
  for (const extra of [2, 5, 8]) {
    verify(x, y, extra, 1, 0, part);
    verify(x, x, extra, 0, 2, part);
  }
}

console.log({ exactChecks, homometricBounds });
