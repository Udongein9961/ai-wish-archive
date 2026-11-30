import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import { admissibleRoots } from './integer-polynomial-roots.mjs';

// Powers use the exponents of p^a and p^(s-a), respectively.
const X = [[0, 0], [1, 0], [3, 3], [6, 5], [6, 6], [7, 7], [8, 7], [9, 9]];
const Y = [[0, 0], [1, 0], [2, 2], [3, 2], [3, 3], [6, 6], [8, 7], [9, 9]];
const plus = ([a, b], [c, d]) => [a + c, b + d];
const minus = ([a, b], [c, d]) => [a - c, b - d];

function put(map, exponent, coefficient) {
  const key = exponent.join(',');
  map.set(key, (map.get(key) ?? 0) + coefficient);
  if (map.get(key) === 0) map.delete(key);
}

const rows = map => [...map].map(([key, c]) => [key.split(',').map(Number), c]);
const make = (...terms) => new Map(terms.map(([a, b, c]) => [`${a},${b}`, c]));
function multiply(a, b) {
  const result = new Map();
  for (const [u, c] of rows(a)) for (const [v, d] of rows(b)) put(result, plus(u, v), c * d);
  return result;
}

const scale = (map, c) => new Map([...map].map(([key, value]) => [key, c * value]));
const common = make([1, 1, 1], [1, 2, -1], [2, 2, -1], [2, 3, 1]);
const reducedA = make([4, 4, 25], [3, 4, 25], [4, 3, 106], [3, 3, -31], [2, 3, -25],
  [4, 2, 25], [3, 2, -15], [2, 2, -56], [3, 1, 25], [2, 1, -40], [1, 1, 40],
  [0, 1, 25], [2, 0, -25], [1, 0, 24], [0, 0, 1]);
const reducedS = make([4, 3, 1], [3, 3, -1], [3, 2, -1], [2, 2, -1], [2, 1, -1],
  [1, 1, 1], [1, 0, 1], [0, 0, -1]);
const boundary = make([2, 1, 1], [3, 2, 1], [4, 3, 1]);
const reducedBoundaryConstant = scale(multiply(boundary, make([0, 1, 1], [0, 0, 1])), 19);
const reducedBoundaryLinear = scale(multiply(boundary, make([0, 1, 9], [0, 0, 7])), -6);

const equal = (a, b) => assert.deepEqual([...a].sort(), [...b].sort());
const [distance, S, A, c0, c1] = Array.from({ length: 5 }, () => new Map());
for (const [v, sign] of [[X, 1], [Y, -1]]) {
  assert.deepEqual(minus(v[4], v[3]), [0, 1]);
  assert.deepEqual(v.filter((_, i) => i % 2 === 1).reduce((sum, point, i) =>
    plus(sum, minus(point, v[2 * i])), [0, 0]), [6, 5]);
  for (const [i, x] of v.entries()) {
    for (const pos of [x, minus(v.at(-1), v[7 - i])]) {
      put(c0, pos, -19 * sign);
      put(c1, pos, 6 * (2 * i + 1) * sign);
    }
    for (let j = i + 1; j < v.length; j++) put(distance, minus(v[j], x), sign);
    for (let j = 0; j < v.length; j++) for (let k = 0; k < v.length; k++) {
      put(S, minus(v[Math.max(i, j, k)], v[Math.min(i, j, k)]), sign);
      for (let l = 0; l < v.length; l++) {
        const [e, f, g, h] = [i, j, k, l].sort((a, b) => a - b).map(index => v[index]);
        put(A, plus(minus(f, e), minus(h, g)), 25 * sign);
        put(A, minus(h, e), 16 * sign);
      }
    }
  }
}
assert.equal(distance.size, 0);
equal(A, scale(multiply(common, reducedA), 24));
equal(S, scale(multiply(common, reducedS), 6));
equal(c0, multiply(common, reducedBoundaryConstant));
equal(c1, multiply(common, reducedBoundaryLinear));

function verifyLeading(poly, k, l, expected) {
  assert.equal(poly.get(`${k},${l}`), expected);
  assert(rows(poly).every(([[a, b]]) => a <= k && b <= l));
}
verifyLeading(A, 6, 7, 600);
verifyLeading(S, 6, 6, 6);
verifyLeading(c0, 6, 7, 19);
verifyLeading(c1, 6, 7, -54);
for (const poly of [A, S, c1]) assert([...poly.values()].every(c => c % 3 === 0));
const budget = map => [...map.values()].reduce((sum, c) => sum + Math.abs(c), 0);
assert(budget(reducedA) < 500 && budget(reducedS) <= 8);

const cubic = [scale(reducedBoundaryConstant, -2), scale(reducedBoundaryLinear, -2),
  scale(reducedS, -96), reducedA];
for (let a = 1; a <= 11; a++) for (let b = 1; b <= 11; b++) {
  const bound = Math.max(...cubic.flatMap(poly => rows(poly).map(([[i, j]]) => i * a + j * b)));
  const polynomial = cubic.map(poly => rows(poly).reduce((sum, [[i, j], c]) =>
    sum + BigInt(c) * (-3n) ** BigInt(bound - i * a - j * b), 0n));
  assert.deepEqual(admissibleRoots(polynomial), [], `Zero-margin exception ${a},${b}`);
}

let cyclotomicChecks = 0;
for (const a of [1, 2]) for (const b of [1, 3]) for (const v of [X, Y]) {
  const points = v.map(([i, j]) => i * a + j * b);
  for (const [L, R] of [[0, 0], [1, 3], [4, 2]]) for (const r of [3, 5]) {
    const marks = new Set(points.map(point => point + L));
    const parts = Array.from({ length: points.at(-1) + 1 + L + R }, (_, i) => marks.has(i) ? r : 4);
    const coefficients = [0n, 0n, 0n, 0n];
    for (const [i, c] of specialization(parts).entries()) coefficients[i % 4] += c;
    assert.equal(coefficients[1] - coefficients[3], 0n);
    assert.equal(coefficients[0] - coefficients[2], -4n * (-3n) ** BigInt(L + b + R));
    cyclotomicChecks++;
  }
}

console.log({ symbolicIdentities: 4, finiteZeroMarginCases: 121, cyclotomicChecks });
