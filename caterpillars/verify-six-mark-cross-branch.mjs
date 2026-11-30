import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';

const variable = (count, j) => Array.from({ length: count + 1 }, (_, i) => i === j ? 1n : 0n);
const variablesOf = (count) => Array.from({ length: count }, (_, i) => variable(count, i + 1));
const plus = (x, y) => x.map((t, i) => t + y[i]);
const sum = (vectors) => vectors.reduce(plus);
const difference = (x, y, cx = 1n, cy = 1n) => x.map((t, i) => cx * t - cy * y[i]);
const scale = (vector, factor) => vector.map(x => x * factor);

function terms(gaps, coefficient, offset) {
  const result = [];
  const span = sum(gaps);
  for (let i = 0; i < gaps.length; i++) {
    for (let j = i + 1; j <= gaps.length; j++) {
      const exponent = difference(difference(span, sum(gaps.slice(i, j))), offset);
      result.push({ exponent, denominator: 1n, coefficient });
    }
  }
  return result;
}

function gcd(a, b) {
  if (a < 0n) a = -a;
  if (b < 0n) b = -b;
  while (b !== 0n) [a, b] = [b, a % b];
  return a;
}

function primitive(row) {
  const divisor = row.reduce(gcd, 0n);
  return divisor === 0n ? row : row.map(x => x / divisor);
}

// Rows are equations f=0 for integer affine forms f, each with a positive pivot.
function addEquation(rows, f) {
  for (const [pivot, row] of rows) {
    if (f[pivot] !== 0n) f = primitive(difference(f, row, row[pivot], f[pivot]));
  }
  const p = f.findIndex((x, i) => i > 0 && x !== 0n);
  if (p === -1) {
    assert.notEqual(f[0], 0n, 'identical forms should have been merged');
    return null;
  }
  if (f[p] < 0n) f = f.map(x => -x);
  return [...rows.map(([pivot, row]) =>
    [pivot, row[p] === 0n ? row : primitive(difference(row, f, f[p], row[p]))]), [p, f]]
    .sort(([p], [q]) => p - q);
}

function substitute(rows, exponent, denominator) {
  for (const [p, row] of rows) {
    if (exponent[p] === 0n) continue;
    const numerator = difference(exponent, row, row[p], exponent[p]);
    const divisor = numerator.reduce(gcd, denominator * row[p]);
    exponent = numerator.map(x => x / divisor);
    denominator = denominator * row[p] / divisor;
  }
  return { exponent, denominator };
}

// Normalize without evaluating the free variables. If z=-3 then c z^e can be
// replaced by (c-3k) z^e - k z^(e+1), reducing total coefficient magnitude.
function normalizePolynomial(rows, input, carry) {
  const table = new Map();
  function put(term) {
    const key = `${term.exponent}/${term.denominator}`;
    const old = table.get(key);
    if (old) old.coefficient += term.coefficient;
    else table.set(key, term);
  }
  for (const t of input) {
    put({ ...substitute(rows, t.exponent, t.denominator), coefficient: t.coefficient });
  }
  let again = carry;
  while (again) {
    again = false;
    for (const t of table.values()) {
      const k = t.coefficient / 3n;
      if (k === 0n) continue;
      t.coefficient -= 3n * k;
      const next = t.exponent.slice();
      next[0] += t.denominator;
      put({ exponent: next, denominator: t.denominator, coefficient: -k });
      again = true;
    }
  }
  return [...table.values()].filter(t => t.coefficient !== 0n);
}

function certify({ variables, original, initialRows = [], classifyHomometry }) {
  const memo = new Set();
  let rejectedVariables = 0, uniquelyMinimal = 0, inconsistent = 0, maximumRank = 0, homometric = 0;

  function check(rows, input) {
    const key = rows.map(([_, row]) => row.join(',')).join('|');
    if (memo.has(key)) return;
    memo.add(key);
    maximumRank = Math.max(maximumRank, rows.length);

    for (const f of variables) {
      const { exponent, denominator } = substitute(rows, f, 1n);
      const coefficients = exponent.slice(1);
      // The free coordinates are original variables, each at least one.
      if ((coefficients.every(x => x <= 0n) && exponent.reduce((x, y) => x + y) < denominator)
          || (coefficients.every(x => x === 0n) && exponent[0] % denominator !== 0n)) {
        rejectedVariables++;
        return;
      }
    }

    const reduced = normalizePolynomial(rows, input, true);
    if (reduced.length === 0) {
      assert(classifyHomometry, 'an affine branch may contain solutions');
      // Test the ORIGINAL sum with no carries. Equality of exponent forms
      // here is an identity of the full distance-complement polynomials.
      assert.equal(normalizePolynomial(rows, original, false).length, 0, 'found a carry-only branch');
      homometric++;
      classifyHomometry(rows);
      return;
    }
    const minimumCandidates = reduced.filter(x => !reduced.some(y => {
      if (x === y) return false;
      const comparison = difference(x.exponent, y.exponent, y.denominator, x.denominator);
      return comparison.slice(1).every(z => z >= 0n) && comparison.reduce((a, b) => a + b) > 0n;
    }));
    assert(minimumCandidates.length > 0);
    if (minimumCandidates.length === 1) {
      uniquelyMinimal++;
      return;
    }

    // If the sum vanishes, its least exponent is attained at least twice.
    for (let i = 0; i < minimumCandidates.length; i++) {
      for (let j = i + 1; j < minimumCandidates.length; j++) {
        const x = minimumCandidates[i], y = minimumCandidates[j];
        const equality = difference(x.exponent, y.exponent, y.denominator, x.denominator);
        const next = addEquation(rows, equality);
        if (next) {
          assert.equal(next.length, rows.length + 1);
          check(next, reduced);
        } else {
          inconsistent++;
        }
      }
    }
  }

  check(initialRows, original);
  return { symbolicStates: memo.size, rejectedVariables, uniquelyMinimal,
    inconsistent, maximumRank, homometric, carryOnly: 0 };
}

function crossBranches() {
  const variables = variablesOf(6);
  const [a, b, c, d, u, v] = variables;
  const e = plus(a, b), A = [a, plus(b, u), plus(c, v), d, e], B = [a, b, c, plus(d, u), plus(e, v)];
  assert.deepEqual(sum(A), sum(B));
  const original = [...terms(A, 1n, e), ...terms(B, -1n, e)];
  assert.equal(normalizePolynomial([], original, false).length, 20);
  return certify({ variables, original });
}

function pointsOf(gaps) {
  const origin = gaps[0].map(() => 0n);
  return [origin, ...gaps.map((_, j) => sum(gaps.slice(0, j + 1)))];
}

function model(p, q) {
  const origin = p.map(() => 0n), twiceP = scale(p, 2n), twiceQ = scale(q, 2n);
  const last = difference(scale(q, 3n), p);
  return [
    [origin, p, difference(q, twiceP), difference(twiceQ, twiceP), twiceQ, last],
    [origin, p, plus(twiceP, q), plus(p, twiceQ), difference(twiceQ, p), last],
  ];
}

function orderedDifferences(points) {
  return points.flatMap((x, i) => points.filter((_, j) => j !== i).map(y => difference(x, y).join(','))).sort();
}

const [firstParameter, secondParameter] = variablesOf(2);
const [modelA, modelB] = model(firstParameter, secondParameter);
assert.deepEqual(orderedDifferences(modelA), orderedDifferences(modelB));

function classifyLeaf(rows, A, B) {
  function key(points) {
    return points.map(x => {
      const { exponent, denominator } = substitute(rows, x, 1n);
      return `${exponent}/${denominator}`;
    }).sort().join('|');
  }

  if (key(A) === key(B) || key(A.map(x => difference(A.at(-1), x))) === key(B)) return 'congruent';

  function matches(X, Y) {
    const keyX = key(X), keyY = key(Y);
    for (let i = 0; i < 6; i++) {
      for (let j = 0; j < 6; j++) {
        if (i === j) continue;
        for (let k = 0; k < 6; k++) {
          if (k === i || k === j) continue;
          // Choose the images of model positions 0, p and q-2p in X.
          const p = difference(X[j], X[i]);
          const q = plus(difference(X[k], X[i]), scale(p, 2n));
          const [candidateX, candidateY] = model(p, q);
          if (key(candidateX.map(x => plus(x, X[i]))) !== keyX) continue;
          // One of the model Y points must be the normalized origin of Y.
          for (const origin of candidateY) {
            for (const sign of [1n, -1n]) {
              if (key(candidateY.map(y => scale(difference(y, origin), sign))) === keyY) return true;
            }
          }
        }
      }
    }
    return false;
  }

  assert(matches(A, B) || matches(B, A), 'unclassified affine homometry branch');
  return 'bekirGolomb';
}

function distanceMultiset() {
  const variables = variablesOf(9);
  const [a, b, c, d, x, b2, c2, d2, y] = variables;
  const one = variable(9, 0);
  const e = difference(plus(a, x), one), e2 = difference(plus(a, y), one);
  const A = [a, b, c, d, e], B = [a, b2, c2, d2, e2];
  const initialRows = addEquation([], difference(sum(A), sum(B)));
  assert(initialRows);
  const original = [...terms(A, 1n, a), ...terms(B, -1n, a)];
  const pointsA = pointsOf(A), pointsB = pointsOf(B);
  const classes = { congruent: 0, bekirGolomb: 0 };
  const result = certify({ variables, original, initialRows, classifyHomometry: (rows) => {
    classes[classifyLeaf(rows, pointsA, pointsB)]++;
  } });
  return { ...result, ...classes };
}

const cross = crossBranches();
const distance = distanceMultiset();

const powers = Array.from({ length: 46 }, (_, i) => (-3n) ** BigInt(i));
function markedStatistics(points) {
  const distances = [];
  const H = points.at(-1);
  let Q = 0n, o = 0;
  for (let i = 0; i < 6; i++) {
    o += (i % 2 === 0 ? -1 : 1) * points[i];
    for (let j = i + 1; j < 6; j++) {
      const k = points[j] - points[i];
      distances.push(k);
      Q += powers[H-k];
    }
  }
  return { Q, o, distances: distances.sort((x, y) => x - y) };
}

let pairDistanceChecks = 0, equalQPairs = 0;
for (let H = 5; H <= 45; H++) {
  const table = new Map();
  for (let a = 1; a < H - 3; a++) {
    for (let b = a + 1; b < H - 2; b++) {
      for (let c = b + 1; c < H - 1; c++) {
        for (let d = c + 1; d < H; d++) {
          if (a > H - d || (a === H - d && b > H - c)) continue;
          const stat = markedStatistics([0, a, b, c, d, H]);
          const previous = table.get(stat.Q) ?? [];
          for (const prior of previous) {
            assert.deepEqual(prior.distances, stat.distances);
            assert.notEqual(prior.o, stat.o);
            equalQPairs++;
          }
          previous.push(stat);
          table.set(stat.Q, previous);
          pairDistanceChecks++;
        }
      }
    }
  }
}

const repeatedDistanceExample = [[0, 1, 2, 6, 8, 11], [0, 1, 6, 7, 9, 11]];
const [statsA, statsB] = repeatedDistanceExample.map(markedStatistics);
assert.deepEqual(statsA.distances, statsB.distances);
assert(statsA.distances.some((x, i) => i > 0 && x === statsA.distances[i - 1]));
assert.deepEqual([statsA.o, statsB.o], [8, 4]);
let polynomialChecks = 0;
for (const r of [3, 5, 7]) {
  const values = repeatedDistanceExample.map((points) => {
    const parts = Array.from({ length: 12 }, (_, i) => points.includes(i) ? r : 4);
    polynomialChecks++;
    return specialization(parts).reduce((sum, c, i) => sum + (i % 2 ? -c : c), 0n);
  });
  assert.deepEqual(values, [108n, 8748n]);
}

console.log(JSON.stringify({ cross, distance, pairDistanceChecks, equalQPairs, polynomialChecks }));
