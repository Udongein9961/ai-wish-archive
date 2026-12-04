import assert from 'node:assert/strict';
import { specialization, spineTwoColors } from './coloring-polynomial.mjs';

// Affine forms list a constant followed by the coefficients of a,b,c,d,e,f,g,j.
const width = 9;
const constant = (n) => [BigInt(n), ...Array(width - 1).fill(0n)];
const scale = (x, k) => x.map((value) => value * BigInt(k));
const add = (x, y) => x.map((value, i) => value + y[i]);
const subtract = (x, y) => add(x, scale(y, -1));
const variables = Array.from({ length: width - 1 }, (_, i) =>
  constant(0).map((value, j) => i + 1 === j ? 1n : value));
const [a, b, c, d, e, f, g, j] = variables;
const make = (n, ...terms) => terms.reduce((row, term) => add(row, term), constant(n));
const asForm = (x) => typeof x === 'number' ? constant(x) : x;

function gcd(a, b) {
  if (a < 0n) a = -a;
  if (b < 0n) b = -b;
  while (b !== 0n) [a, b] = [b, a % b];
  return a;
}

function prune(rows) {
  const kept = new Map();
  for (const row of rows) {
    if (row.slice(1).every((entry) => entry === 0n)) {
      if (row[0] < 0n) return null;
      continue;
    }
    const divisor = row.reduce(gcd, 0n);
    const reduced = row.map((entry) => entry / divisor);
    kept.set(reduced.join(','), reduced);
  }
  return [...kept.values()];
}

// Exact Fourier–Motzkin elimination of constraints of the form row >= 0.
function feasible(rows) {
  let current = prune(rows);
  const columns = new Set(Array.from({ length: width - 1 }, (_, i) => i + 1));
  while (current && columns.size) {
    const cost = (i) => current.filter((row) => row[i] > 0n).length *
      current.filter((row) => row[i] < 0n).length;
    const [column] = [...columns].sort((i, k) => cost(i) - cost(k));
    columns.delete(column);
    const positive = current.filter((row) => row[column] > 0n);
    const negative = current.filter((row) => row[column] < 0n);
    const next = current.filter((row) => row[column] === 0n);
    for (const lower of positive) {
      for (const upper of negative) {
        next.push(add(scale(lower, -upper[column]), scale(upper, lower[column])));
      }
    }
    current = prune(next);
  }
  return current !== null;
}

function impliesZero(rows, expression) {
  if (expression.every((value) => value === 0n)) return true;
  // All original unknowns and coefficients are integers. A nonzero value
  // satisfies at least one of these two weak inequalities.
  return !feasible([...rows, add(expression, constant(-1))]) &&
    !feasible([...rows, add(scale(expression, -1), constant(-1))]);
}

const cases = new Map([
  ['3445/3545/0', [1, [3, 4, 4, make(1, j)], [3, 5, 4, j]]],
  ['3455/3554/1', [1, [3, 4, make(-11, scale(g, 3)), make(-1, g)],
    [3, make(-12, scale(g, 3)), g, 4]]],
  ['3455/3555/0', [1, [3, 4, g, make(1, j)], [3, 5, g, j]]],
  ['3455/3555/1', [1, [3, 4, make(-4, scale(g, 3), scale(j, -2)), make(-1, g)],
    [3, make(-1, scale(g, 3), scale(j, -3)), g, j]]],
  ['3554/3555/1', [1, [3, make(-1, g), make(7, g, scale(j, -2)), 4],
    [3, make(10, g, scale(j, -3)), g, j]]],
  ['3555/3555/1', [2, [6, make(9, scale(f, -1), scale(g, 3), scale(j, -3)),
    make(-6, scale(f, 2), scale(j, 2)), make(-3, f, scale(g, -1), scale(j, 3))],
    [6, scale(f, 2), scale(g, 2), scale(j, 2)]]],
  ['4345/4355/1', [1, [4, 3, 4, 6], [4, 3, 5, 5]]],
  ['4345/5355/1', [1, [4, 3, 4, make(-10, scale(g, 3))],
    [make(-7, scale(g, 2)), 3, g, 5]]],
  ['4355/5355/1', [1, [4, 3, make(-1, j), make(2, scale(g, 3), scale(j, -2))],
    [make(5, scale(g, 2), scale(j, -2)), 3, g, j]]],
  ['5345/5355/1', [1, [make(-1, j), 3, 4, make(-14, scale(g, 3), j)],
    [make(-11, scale(g, 2), j), 3, g, j]]],
  ['5355/5355/1', [3, [make(6, e, scale(g, -2), scale(j, 2)), 9,
    make(3, scale(e, -1), scale(g, 2), j), make(-9, scale(e, 3), scale(g, 3))],
    [scale(e, 3), 9, scale(g, 3), scale(j, 3)]]],
]);

const weights = [1, 2, 2, 1];
const weight = (p, leafCount) => p.reduce((sum, value, i) => sum + (value === leafCount ? weights[i] : 0), 0);

function eighthAdjustment(mask, [a, b, c, d]) {
  const terms = [scale(add(a, d), -2)];
  if (mask[0] === 3) terms.push(make(5, c));
  if (mask[1] === 3) terms.push(make(10, c, d));
  if (mask[2] === 3) terms.push(make(10, a, b));
  if (mask[3] === 3) terms.push(make(5, b));
  return make(weight(mask, 4) + Number(mask[0] === 3 && mask[2] === 3) +
    Number(mask[1] === 3 && mask[3] === 3), ...terms);
}

function shapes() {
  const result = [];
  for (let code = 0; code < 81; code++) {
    const mask = [27, 9, 3, 1].map((base) => 3 + Math.floor(code / base) % 3);
    if (mask.includes(3) && mask.join('') <= mask.toReversed().join('')) result.push(mask);
  }
  return result;
}

const covered = new Set();
let linearSystems = 0;
let impossible = 0;
let trivial = 0;
const masks = shapes();
for (const [i, left] of masks.entries()) {
  for (const right of masks.slice(i)) {
    if (weight(left, 3) !== weight(right, 3)) continue;
    const reversibleMask = (mask) => mask.join('') === mask.toReversed().join('');
    const x = left.map((t, i) => t === 5 ? variables[i] : constant(t));
    const y = right.map((t, i) => t === 5 ? variables[i + 4] : constant(t));
    const limits = [...left, ...right].flatMap((t, i) =>
      t === 5 ? [make(-5, variables[i])] : []);
    for (const swap of [0, 1]) {
      if (swap && (reversibleMask(left) || reversibleMask(right))) continue;
      const alt = (v) => [add(v[0], v[2]), add(v[1], v[3])];
      const [xOdd, xEven] = alt(x);
      const [yOdd, yEven] = swap ? alt(y).toReversed() : alt(y);
      const equations = [subtract(xOdd, yOdd), subtract(xEven, yEven),
        subtract(eighthAdjustment(left, x), eighthAdjustment(right, y))];
      const constraints = [...limits, ...equations.flatMap((row) => [row, scale(row, -1)])];
      const key = `${left.join('')}/${right.join('')}/${swap}`;
      linearSystems++;
      if (!feasible(constraints)) {
        impossible++;
      } else if ([y, y.toReversed()].some((candidate) =>
        x.every((entry, i) => impliesZero(constraints, subtract(entry, candidate[i]))))) {
        trivial++;
      } else {
        const certificate = cases.get(key);
        assert(certificate, `Missing symbolic case ${key}`);
        const [factor, numeratorX, numeratorY] = certificate;
        for (const [word, numerator] of [[x, numeratorX], [y, numeratorY]]) {
          for (const [i, entry] of word.entries()) {
            assert(impliesZero(constraints, subtract(scale(entry, factor), asForm(numerator[i]))), key);
          }
        }
        covered.add(key);
      }
    }
  }
}
assert.equal(covered.size, cases.size);

const varKernel = [27, -9, 3, -1];
const centeredQuadratic = (word) => word.reduce((s, a, i) => s + word.reduce((t, b, j) =>
  t + (a - 3) * (b - 3) * varKernel[Math.abs(i - j)], 0), 0);
const full = (word) => specialization(word.map((leafCount) => leafCount + 1));

let coefficientChecks = 0;
const seen = new Map();
let equalQuadratic = 0;
for (let a = 3; a <= 70; a++) {
  for (let b = 3; b <= 70; b++) {
    for (let c = 3; c <= 70; c++) {
      for (let d = a; d <= 70; d++) {
        if ((a === d && b > c) || Math.min(a, b, c, d) !== 3) continue;
        const word = [a, b, c, d];
        const [A, B] = [a + c, b + d];
        const total = A + B;
        const mask = word.map((leafCount) => Math.min(leafCount, 5));
        const adjust = Number(eighthAdjustment(mask, word.map(constant))[0]);
        const signature = `${Math.min(A, B)},${Math.max(A, B)},${weight(mask, 3)},${adjust},${centeredQuadratic(word)}`;
        if (Math.max(...word) <= 8) {
          const polynomial = full(word);
          const alternating = spineTwoColors(4, A, B);
          assert.equal(polynomial[7] - alternating[7], BigInt(6 + weight(mask, 3)));
          assert.equal(polynomial[8] - alternating[8], BigInt(8 + 4 * total + adjust));
          coefficientChecks++;
        }
        if (seen.has(signature)) {
          const earlier = seen.get(signature);
          assert.notEqual(full(earlier)[9], full(word)[9]);
          equalQuadratic++;
        } else {
          seen.set(signature, word);
        }
      }
    }
  }
}
assert.equal(full([3, 11, 9, 4])[9] - full([3, 7, 12, 5])[9], 16n);

console.log({
  linearSystems, impossible, trivial, explicitCases: covered.size, coefficientChecks,
  reflectionRepresentatives: seen.size + equalQuadratic, equalQuadratic,
});
