import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { addEquation, difference, gcd, plus, primitive, substitute, sum, variable,
  variablesOf, verifySevenEnergy } from './verify-seven-mark-energy.mjs';

const variables = variablesOf(11);
const [a, b, c, d, e, x, b2, c2, d2, e2, y] = variables;
const gapsA = [a, b, c, d, e, plus(a, x)];
const gapsB = [a, b2, c2, d2, e2, plus(a, y)];
const zero = form => form.every(coefficient => coefficient === 0n);
const json = value => JSON.stringify(value, (_, item) => typeof item === 'bigint' ? item.toString() : item);

function distances(gaps) {
  return gaps.flatMap((_, i) => gaps.slice(i).map((_, j) => sum(gaps.slice(i, i + j + 1))));
}

const distancesA = distances(gapsA);
const distancesB = distances(gapsB);

function inducedHomogeneousRows(leaf) {
  function byRestrictedDistance(forms) {
    const groups = new Map();
    for (const form of forms) {
      // The branching variables x and y were one plus their present values.
      const shifted = form.slice();
      shifted[0] -= shifted[6] + shifted[11];
      const { exponent, denominator } = substitute(leaf, shifted, 1n);
      const key = `${exponent}/${denominator}`;
      if (!groups.has(key)) groups.set(key, []);
      groups.get(key).push(form);
    }
    return groups;
  }
  const A = byRestrictedDistance(distancesA), B = byRestrictedDistance(distancesB);
  assert.equal(A.size, B.size);
  let rows = [];
  for (const [key, left] of A) {
    const right = B.get(key);
    assert(right);
    assert.equal(left.length, right.length);
    for (let i = 0; i < left.length; i++) {
      const relation = difference(left[i], right[i]);
      if (zero(substitute(rows, relation, 1n).exponent)) continue;
      rows = addEquation(rows, relation);
      assert(rows);
    }
  }
  return rows;
}

function identicallyCongruent(rows) {
  const equalWords = other => gapsA.every((left, i) =>
    zero(substitute(rows, difference(left, other[i]), 1n).exponent));
  return equalWords(gapsB) || equalWords(gapsB.toReversed());
}

function containedIn(smaller, bigger) {
  return bigger.every(([, equation]) => zero(substitute(smaller, equation, 1n).exponent));
}

function feasible(rows) {
  const one = variable(11, 0);
  // By common scaling, positive gaps can all be required to be at least one.
  // The two excesses over the smaller end gap may equal zero.
  const lower = variables.map((form, i) => i === 5 || i === 10 ? form : difference(form, one));
  let inequalities = lower.map(form => substitute(rows, form, 1n).exponent);
  const eliminated = new Set(rows.map(([pivot]) => pivot));
  while (eliminated.size < 11) {
    let best;
    for (let v = 1; v <= 11; v++) {
      if (eliminated.has(v)) continue;
      const positive = [], negative = [], zeros = [];
      for (const form of inequalities) {
        if (form[v] > 0n) positive.push(form);
        else if (form[v] < 0n) negative.push(form);
        else zeros.push(form);
      }
      const size = positive.length * negative.length + zeros.length;
      if (!best || size < best.size) best = { v, positive, negative, zeros, size };
    }
    const { v, positive, negative, zeros } = best;
    const next = new Map(zeros.map(form => [form.join(), form]));
    // Fourier–Motzkin elimination combines every lower bound with every upper bound.
    for (const p of positive) for (const n of negative) {
      const form = primitive(difference(p, n, -n[v], -p[v]));
      if (zero(form.slice(1)) && form[0] < 0n) return false;
      next.set(form.join(), form);
    }
    eliminated.add(v);
    inequalities = [...next.values()];
  }
  return inequalities.every(form => form[0] >= 0n);
}

function scaledPointForms(rows) {
  const origin = variables[0].map(() => 0n);
  const free = variables.map((_, i) => i + 1).filter(i => !rows.some(([pivot]) => pivot === i));
  const coordinates = gaps => [origin, ...gaps.map((_, j) => sum(gaps.slice(0, j + 1)))];
  const pair = [gapsA, gapsB].map(gaps => coordinates(gaps).map(form => substitute(rows, form, 1n)));
  const denominator = pair.flat().reduce((lcm, term) => lcm * term.denominator / gcd(lcm, term.denominator), 1n);
  return pair.map(points => points.map(({ exponent, denominator: d }) => {
    assert.equal(exponent[0], 0n);
    return free.map(i => exponent[i] * (denominator / d));
  }));
}

const scale = (vector, factor) => vector.map(x => x * factor);
const multisetKey = forms => forms.map(form => form.join(',')).sort().join('|');

function modelContains(target, source) {
  const dimension = source[0][0].length;
  function match(modelX, modelY, observedX, observedY) {
    const first = modelX.find(form => !zero(form));
    assert(first);
    const second = dimension === 2 ? modelX.find(form => first[0] * form[1] !== first[1] * form[0]) : null;
    assert(dimension === 1 || second);
    const determinant = dimension === 1 ? first[0] : first[0] * second[1] - first[1] * second[0];
    const keyX = multisetKey(observedX.map(form => scale(form, determinant)));
    const keyY = multisetKey(observedY.map(form => scale(form, determinant)));
    for (let i = 0; i < 7; i++) for (let j = 0; j < 7; j++) {
      if (i === j) continue;
      for (let k = 0; k < (dimension === 1 ? 1 : 7); k++) {
        if (dimension === 2 && (k === i || k === j)) continue;
        const u = difference(observedX[j], observedX[i]);
        const v = difference(observedX[k], observedX[i]);
        // Apply the inverse one- or two-dimensional model basis by Cramer's rule.
        // Multiplying all coordinates by its determinant keeps comparisons integral.
        const numerator = dimension === 1 ? ([c]) => scale(u, c) : ([c, d]) =>
          difference(u, v, c * second[1] - d * second[0], c * first[1] - d * first[0]);
        const tx = modelX.map(form => plus(numerator(form), scale(observedX[i], determinant)));
        if (multisetKey(tx) !== keyX) continue;
        const ty = modelY.map(numerator);
        for (const origin of ty) for (const sign of [1n, -1n]) {
          if (multisetKey(ty.map(form => scale(difference(form, origin), sign))) === keyY) return true;
        }
      }
    }
    return false;
  }
  const [A, B] = target, [X, Y] = source;
  return match(X, Y, A, B) || match(Y, X, A, B);
}

const createModel = (...sets) => sets.map(points => points.map(form => form.map(BigInt)));
const createScaledPair = (...sets) => createModel(...sets.map(points => points.map(point => [point])));
const models = [
  createModel([[0, 0], [1, 0], [5, 0], [0, 1], [1, 1], [3, 1], [6, 1]],
    [[0, 0], [1, 0], [3, 0], [6, 0], [1, 1], [2, 1], [6, 1]]),
  createScaledPair([0, 1, 5, 10, 12, 13, 16], [0, 1, 4, 5, 11, 13, 16]),
  createScaledPair([0, 1, 7, 9, 11, 12, 15], [0, 1, 3, 4, 9, 11, 15]),
  createScaledPair([0, 2, 7, 9, 12, 13, 17], [0, 2, 4, 7, 11, 12, 17]),
  createScaledPair([0, 2, 7, 8, 9, 12, 15], [0, 2, 3, 7, 9, 10, 15]),
  createScaledPair([0, 1, 5, 7, 8, 10, 12], [0, 1, 2, 5, 7, 9, 12]),
];

function signedDifferences(points) {
  return multisetKey(points.flatMap((x, i) => points.filter((_, j) => j !== i).map(y => difference(x, y))));
}

for (const [i, [A, B]] of models.entries()) {
  assert.equal(signedDifferences(A), signedDifferences(B));
  assert(models.slice(0, i).every(model => !modelContains([A, B], model)));
  const picked = i === 0 ? [1n, 7n] : [1n];
  const evaluate = points => points.map(form => form.reduce((value, coefficient, j) => value + coefficient * picked[j], 0n));
  const actualA = evaluate(A), actualB = evaluate(B);
  assert.equal(new Set(actualA).size, 7);
  assert.equal(new Set(actualB).size, 7);
  const sameUpToIsometry = (X, Y) => Y.some(y => [1n, -1n].some(sign => {
    const shifted = new Set(X.map(x => y + sign * x));
    return Y.every(z => shifted.has(z));
  }));
  assert(!sameUpToIsometry(actualA, actualB));
}

function verifyExceptionalMargins() {
  function toggledAtMarks(points) {
    let h = points[2] - points[1] + points[4] - points[3] + points[6] - points[5];
    return [h, ...points.slice(1).map((point, index) => {
      h += (index % 2 === 0 ? 1n : -1n) * (point - points[index]);
      return h;
    })];
  }
  const signatures = models.slice(1).map(model => model.map(points => toggledAtMarks(points.map(([x]) => x))));
  const signAt = index => index % 2 === 0 ? 1n : -1n;
  const signedSum = (points, power) => points.reduce((sum, h, j) => sum + signAt(j) * power(h), 0n);
  const ordinarySum = (points, power) => points.reduce((sum, h) => sum + power(h), 0n);
  const endpoints = (points, power, left = 0n, right = 0n) => power(points[0] + left) + power(points[6] + right);

  const expected = [
    ['-580/519', '-1400/519', '-607/519', '-1427/519'],
    ['-8/3', '427/45', '-667/45', '-8/3'],
    ['-881/813', '-1064/813', '-476/271', '-537/271'],
    ['-907/582', '-494/291', '-548/291', '-1177/582'],
    ['4/3', '4/3', '10/3', '10/3'],
  ];
  for (const [i, [A, B]] of signatures.entries()) {
    const power = h => (-3n) ** (15n - h);
    const denominator = 3n * (ordinarySum(A, power) - ordinarySum(B, power));
    const constant = 4n * (signedSum(A, power) - signedSum(B, power));
    const responses = [];
    for (const a of [0n, 1n]) for (const b of [0n, 1n]) {
      const numerator = -constant - 2n * (endpoints(A, power, a, 1n - a) - endpoints(B, power, b, 1n - b));
      assert(denominator !== 0n && numerator % denominator !== 0n);
      const divisor = (denominator > 0n ? 1n : -1n) * gcd(numerator, denominator);
      responses.push(`${numerator / divisor}/${denominator / divisor}`);
    }
    assert.deepEqual(responses, expected[i]);
  }

  // Both sides have degree at most thirteen. Fourteen exact evaluation
  // points establish the numerator and denominator factorizations.
  for (let x = 0n; x < 14n; x++) {
    const formulas = [
      { ray: 2, gap: 1n, factor: x**5n * (1n - x*x),
        N: 2n * (x - 1n) * (x*x + x + 1n) * (3n*x**3n + x*x - x + 2n),
        D: 3n * (x**6n - x**5n + 3n*x**4n + x*x - x + 1n) },
      { ray: 3, gap: 4n, factor: x**6n * (1n - x),
        N: 2n * (x - 1n) * (3n*x**5n + 7n*x**4n + 6n*x**3n + 8n*x*x + 8n*x + 6n),
        D: 3n * (x + 1n) * (x**5n + x**4n + x**3n + 2n*x*x + 3n) },
    ];
    const power = h => x ** h;
    for (const { ray, gap, factor, N, D } of formulas) {
      const [A, B] = signatures[ray];
      const numerator = -4n * (signedSum(A, power) - signedSum(B, power))
        - 2n * x ** gap * (endpoints(A, power) - endpoints(B, power));
      const denominator = 3n * (ordinarySum(A, power) - ordinarySum(B, power));
      assert.equal(numerator, factor * N);
      assert.equal(denominator, factor * D);
    }
  }
}

verifyExceptionalMargins();

const [option, file] = process.argv.slice(2);
assert(option === undefined || (option === '--leaves' && file));
let leaves = [];
if (file) {
  // This mode audits previously saved states. Omitting it replays the full proof.
  leaves = JSON.parse(readFileSync(file, 'utf8')).map(rows => rows.map(([p, row]) => [p, row.map(BigInt)]));
} else {
  verifySevenEnergy({ onHomometric: rows => leaves.push(rows) });
}
const subspaces = new Map();
let congruentLeaves = 0;
for (const leaf of leaves) {
  const rows = inducedHomogeneousRows(leaf);
  if (identicallyCongruent(rows)) congruentLeaves++;
  else subspaces.set(json(rows), rows);
}

const maximal = [];
let infeasible = 0, contained = 0;
for (const rows of [...subspaces.values()].sort((a, b) => a.length - b.length)) {
  if (maximal.some(bigger => containedIn(rows, bigger))) contained++;
  else if (!feasible(rows)) infeasible++;
  else maximal.push(rows);
}
const modelsUsed = Array(models.length).fill(0);
for (const rows of maximal) {
  const points = scaledPointForms(rows);
  const index = models.findIndex(model => modelContains(points, model));
  assert(index >= 0, json({ rows, points }));
  modelsUsed[index]++;
}
assert(modelsUsed.every(count => count > 0));
console.log(JSON.stringify({ leaves: leaves.length, congruentLeaves, noncongruentSubspaces: subspaces.size,
  contained, infeasible, maximal: maximal.length, modelsUsed }));
