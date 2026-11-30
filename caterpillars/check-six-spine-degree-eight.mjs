import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import {
  evaluate, integerLattice, leadingTerms, normalizedJet, rationalSystem, roots, signedJet,
  varianceDifference,
} from './check-four-long-spine.mjs';
import { affinePairUnitLiftingPrime, unitLiftingPrime } from './leaf-exponent-lifting.mjs';
import { chartLiftingObstruction } from './leaf-exponent-chart-lifting.mjs';
import { cubicQuadraticSeries } from './cubic-quadratic-jet.mjs';
import { refineQuadraticChart } from './quadratic-affine-refinement.mjs';
import { addEquation, substitute } from './verify-seven-mark-energy.mjs';
import { coefficientsThrough, fieldThirteen, wordsThrough } from './six-spine-coefficient-data.mjs';
import { equalForms } from './check-five-spine-low-degree.mjs';

const degree = 8, cutoff = 5, period = 6;
const selected = new Set((process.argv[2] ?? '1,2,3,4,5,6,7,8,9,10,11,12,13,14,16')
  .split(',').map(Number));
const totalResidue = process.argv[3] === undefined ? undefined : Number(process.argv[3]);
const zero = n => Array(n).fill(0n);
const mod = (v, m) => (v % m + m) % m;
const sum = (a, b) => a + b;
const fixedCounts = [0,46656,99792,15112,26209,3272,3761,4864,1981,664,900,136,34,72,18,0,1];
assert([...selected].every(j => fixedCounts[j] > 0));
assert(totalResidue === undefined || Number.isInteger(totalResidue) && 0 <= totalResidue && totalResidue < 6);

const oddEnds = x => x[0] === 1 && x[5] === 1 && x.slice(1, 5).every(e => e >= 5 && e % 2 === 1);
const oddEndpoint = x => [0, 5].some(i => x[i] === 1 && x.every((e, j) => j === i || e >= 7 && e % 2 === 1));

function isCanonical(leaves) {
  const first = leaves.findIndex((n, i) => n !== leaves[5 - i]);
  return first === -1 || leaves[first] < leaves[5 - first];
}

function* capped(prefix = []) {
  if (prefix.length === 6) {
    if (isCanonical(prefix)) yield prefix;
    return;
  }
  for (let n = 1; n <= cutoff; n++) yield* capped([...prefix, n]);
}

function* representatives(base, index = 0, prefix = []) {
  if (index === 6) {
    if (!base.every((n, i) => n === base[5 - i]) || isCanonical(prefix)) yield prefix;
    return;
  }
  const n = base[index];
  for (let r = n; r < n + (n === cutoff ? period : 1); r++) {
    yield* representatives(base, index + 1, [...prefix, r]);
  }
}

const fields = [[7, [2, 3, 4, 5]], [9, [2, 3, 4, 5, 6, 7]]].flatMap(([m, points]) =>
  points.map(q => {
    const colors = Array.from({ length: 4 }, (_, c) => q ** c % m);
    const total = colors.reduce(sum);
    const powers = [colors];
    for (let i = 1; i < cutoff + period; i++) {
      powers.push(powers.at(-1).map((a, c) => a * (total - colors[c]) % m));
    }
    return { m, q, powers };
  }));

function fieldKey(leaves) {
  return fields.map(({ m, powers }) => {
    let state = powers[leaves[0]];
    for (const e of leaves.slice(1)) {
      const total = state.reduce(sum);
      state = powers[e].map((a, c) => a * (total - state[c]) % m);
    }
    return state.reduce(sum) % m;
  });
}

function data(leaves, words) {
  const e = leaves.map(BigInt);
  const cube = normalizedJet(leaves).flat();
  const signed = signedJet(e, roots[0]);
  const low = coefficientsThrough(words, e, 10);
  const affine = [e.reduce(sum), low[9], ...cube.slice(4), ...signed.slice(2, 4)];
  return { e, cube, signed, low, affine };
}

const buckets = new Map(), typeCounts = {};
for (const base of capped()) {
  const [initial, first] = leadingTerms(base);
  if (initial !== degree || !selected.has(first)) continue;
  const words = wordsThrough(base, 10);
  const free = base.map(n => n === cutoff);
  assert(words.every(({ word }) => word.every((c, i) => c !== 0 || !free[i])));
  for (const leaves of representatives(base)) {
    if (totalResidue !== undefined && leaves.reduce(sum) % period !== totalResidue) continue;
    const { e, cube, signed, low, affine } = data(leaves, words);
    assert(low.slice(0, 8).every(c => c === 0n) && low[8] === BigInt(first));
    const key = [first, ...cube.slice(0, 4), ...signed.slice(0, 2), ...affine.map(x => mod(x, 6n)),
      mod(low[10], 3n), mod(varianceDifference(e, zero(6)), 12n), ...fieldKey(leaves)].join();
    const item = { leaves, free, words, first, affine };
    const bucket = buckets.get(key) ?? [];
    bucket.push(item);
    buckets.set(key, bucket);
    typeCounts[first] = (typeCounts[first] ?? 0) + 1;
  }
}
if (totalResidue === undefined) {
  assert.deepEqual(typeCounts, Object.fromEntries([...selected].map(j => [j, fixedCounts[j]])));
}
const pairs = [...buckets.values()].reduce((n, items) => n + items.length * (items.length + 1) / 2, 0);
console.log(JSON.stringify({ typeCounts, keys: buckets.size, pairs }));

function columns(p) {
  return p.columns ??= [p.affine, p.leaves.flatMap((n, i) => p.free[i]
    ? [data(p.leaves.with(i, n + period), p.words).affine.map((v, j) => v - p.affine[j])] : [])];
}

function forms(p, basis, offset, dimension) {
  return [p.leaves.map((n, i) => {
    const row = p.free[i] ? basis[offset++].map(v => 6n * v) : zero(dimension + 1);
    row[0] += BigInt(n);
    return row;
  }), offset];
}

function paritySignature(p) {
  if (p.paritySignature) return p.paritySignature;
  const sites = p.leaves.flatMap((_, i) => p.free[i] ? [i] : []);
  const finite = new Set();
  for (let mask = 0; mask < 2 ** sites.length; mask++) {
    const x = p.leaves.slice();
    for (const [j, i] of sites.entries()) if (mask >> j & 1) x[i] += period;
    finite.add(fieldThirteen(x).reduce((v, c) => 13 * v + c, 0));
  }
  return p.paritySignature = finite;
}

function compatible(X, Y) {
  return X === Y || [...paritySignature(X)].some(c => paritySignature(Y).has(c));
}

function everyParity(x, y, callback) {
  const d = x[0].length - 1;
  for (let n = 0; n < 2 ** d; n++) {
    const bits = Array.from({ length: d }, (_, i) => BigInt(n >> i & 1));
    const transform = rows => rows.map(r => [evaluate(r, bits), ...r.slice(1).map(c => 2n * c)]);
    callback(transform(x), transform(y));
  }
}

function phaseLeaves(p, x) {
  return x.map(([r], i) => p.free[i] ? Number(mod(r - 1n, 12n) + 1n) : p.leaves[i]);
}

function physicalFloors(p, x) {
  return x.map(([r], i) => p.free[i] ? p.leaves[i] + Number(mod(r - BigInt(p.leaves[i]), 12n)) : p.leaves[i]);
}

function specializeAffine(forms, lattice) {
  return forms.map(row => {
    const out = [row[0], ...zero(lattice.dimension)];
    for (const [i, c] of row.slice(1).entries()) {
      for (const [j, v] of lattice.basis[i].entries()) out[j] += c * v;
    }
    return out;
  });
}

function iType(p, phase) {
  p.iTypes ??= new Map();
  const key = phase.join();
  if (p.iTypes.has(key)) return p.iTypes.get(key);
  const result = { finite: fieldThirteen(phase).join() };
  p.iTypes.set(key, result);
  return result;
}

function iAffineForms(p, rows, phase, type) {
  const base = phase.map(BigInt);
  type.slopes ??= base.map((v, i) => p.free[i]
    ? signedJet(base.with(i, v + 12n), roots[1]).slice(2, 4).map((a, j) => a - type.constant[j + 2])
    : [0n, 0n]);
  return type.constant.slice(2, 4).map((v, k) => rows[0].map((_, j) =>
    rows.reduce((n, row, i) => n + type.slopes[i][k] * ((row[j] - (j === 0 ? BigInt(phase[i]) : 0n)) / 12n),
      j === 0 ? v : 0n)));
}

function addIRoot(X, Y, x, y) {
  const phaseX = phaseLeaves(X, x), phaseY = phaseLeaves(Y, y);
  const TX = iType(X, phaseX), TY = iType(Y, phaseY);
  if (TX.finite !== TY.finite) return null;
  TX.constant ??= signedJet(phaseX.map(BigInt), roots[1]).slice(0, 4);
  TY.constant ??= signedJet(phaseY.map(BigInt), roots[1]).slice(0, 4);
  if (TX.constant[0] !== TY.constant[0] || TX.constant[1] !== TY.constant[1]) return null;
  const d = x[0].length - 1;
  const left = iAffineForms(X, x, phaseX, TX), right = iAffineForms(Y, y, phaseY, TY);
  let equations = [];
  for (const [i, coefficients] of left.entries()) {
    const row = coefficients.map((v, j) => v - right[i][j]);
    if (substitute(equations, row, 1n).exponent.every(c => c === 0n)) continue;
    equations = addEquation(equations, row);
    if (!equations) return null;
  }
  const lattice = integerLattice(equations, d);
  return lattice ? [specializeAffine(x, lattice), specializeAffine(y, lattice)] : null;
}

function leadingLoads(words, forms) {
  const d = forms[0].length - 1;
  return words.filter(({ weight }) => weight === degree)
    .map(({ word }) => Array.from({ length: d + 1 }, (_, j) =>
      word.reduce((n, c, i) => n + (c === 1 ? 0n : forms[i][j]), 0n)));
}

function cubicCancels(a, b) {
  const d = a[0].length;
  for (let i = 1; i < d; i++) for (let j = i; j < d; j++) for (let k = j; k < d; k++) {
    const cubic = rows => rows.reduce((v, row) => v + row[i] * row[j] * row[k], 0n);
    if (cubic(a) !== cubic(b)) return false;
  }
  return true;
}

function twelfth(words, leaves) {
  let out = coefficientsThrough(words, leaves, 12)[12];
  for (const { word, weight } of words) {
    if (weight !== degree) continue;
    const loads = zero(4);
    for (const [i, c] of word.entries()) loads[c] += leaves[i];
    const overlap = loads[0] + loads[3];
    const L = overlap + loads[2], M = overlap + loads[1], E = loads[1] + loads[2];
    out += L * (L - 1n) * (L - 2n) * (L - 3n) / 24n
      + M * L * (L - 1n) / 2n - overlap * (L - 1n) + M * (M - 1n) / 2n + L * E - loads[2];
  }
  return out;
}

function* compositions(total, d, prefix = []) {
  if (d === 1) {
    yield [...prefix, total];
    return;
  }
  for (let k = 0; k <= total; k++) yield* compositions(total - k, d - 1, [...prefix, k]);
}

// The input has total degree at most four. Its third and fourth multivariate
// Newton coefficients vanish exactly when the polynomial is at most quadratic.
function isQuadratic(values, dimension) {
  if (dimension === 0) return true;
  const choices = [[1n], [1n,1n], [1n,2n,1n], [1n,3n,3n,1n], [1n,4n,6n,4n,1n]];
  const cache = new Map();
  function difference(alpha, index = 0, scale = 1n, at = []) {
    if (index === dimension) {
      const key = at.join();
      if (!cache.has(key)) cache.set(key, values(at));
      return scale * cache.get(key);
    }
    let out = 0n;
    for (const [k, c] of choices[alpha[index]].entries()) {
      const sign = (alpha[index] - k) % 2 === 0 ? c : -c;
      out += difference(alpha, index + 1, sign * scale, [...at, BigInt(k)]);
    }
    return out;
  }
  for (const total of [4, 3]) for (const alpha of compositions(total, dimension)) {
    if (difference(alpha) !== 0n) return false;
  }
  return true;
}

function refine(X, Y, x, y, parity = false, extra = false) {
  const loX = parity ? physicalFloors(X, x) : X.leaves, loY = parity ? physicalFloors(Y, y) : Y.leaves;
  const phaseX = parity ? phaseLeaves(X, x) : X.leaves;
  const A = extra ? wordsThrough(loX, 11) : null, B = extra ? wordsThrough(loY, 11) : null;
  const stable = (words, t) => words.every(({ word }) => word.every((c, i) => c !== 0 || !t.free[i]));
  const C = extra ? wordsThrough(loX, 12) : null, D = extra ? wordsThrough(loY, 12) : null;
  const useTwelfth = extra && stable(C, X) && stable(D, Y) && isQuadratic(
    t => twelfth(C, x.map(row => evaluate(row, t))) - twelfth(D, y.map(row => evaluate(row, t))),
    x[0].length - 1);
  let next = null;
  if (extra && stable(A, X) && stable(B, Y)) {
    const a = leadingLoads(A, x), b = leadingLoads(B, y);
    if (cubicCancels(a, b)) next = { multiplier: 1n, subtract: false };
    else if (a.length === 2 && b.length === 2
        && a[0].slice(1).every((v, i) => v + a[1][i + 1] === b[0][i + 1] + b[1][i + 1])) {
      next = { multiplier: 2n, subtract: true };
    }
  }
  const order = extra && loX.every((n, i) => !X.free[i] || n > 5)
    && loY.every((n, i) => !Y.free[i] || n > 5) ? 5 : 4;
  const invariants = (n, t, lo) => [
    coefficientsThrough(t.words, n, 10)[10],
    ...cubicQuadraticSeries(n, lo, t.free, order).slice(4).flat(),
    ...roots.slice(0, parity ? 2 : 1).flatMap(root => signedJet(n, root).slice(4)),
  ];
  const lift = (a, b) => affinePairUnitLiftingPrime(phaseX, a, b)
    || affinePairUnitLiftingPrime(phaseX, a, b.toReversed());
  return refineQuadraticChart(x, y, {
    lowerLeft: loX, lowerRight: loY,
    invariantDifference(a, b) {
      const L = invariants(a, X, loX), R = invariants(b, Y, loY);
      const differences = L.map((v, i) => v - R[i]);
      if (next) {
        const J11 = coefficientsThrough(A, a, 11)[11] - coefficientsThrough(B, b, 11)[11];
        const loads = next.subtract
          ? A.filter(({ weight }) => weight === degree).reduce((n, { word }) =>
            word.reduce((s, c, i) => s + (c === 1 ? 0n : a[i]), n), 0n)
          : 0n;
        differences.push(next.multiplier * J11 - loads * differences[0]);
      }
      if (useTwelfth) differences.push(twelfth(C, a) - twelfth(D, b));
      return [varianceDifference(a, b), ...differences];
    },
    extraObstruction: parity ? (a, b, p) =>
      Boolean(lift(a, b) || extra && chartLiftingObstruction(a, b, 12, p)) : undefined,
  });
}

function fixExponent(row, exponent, dimension) {
  const equation = [row[0] - BigInt(exponent), ...row.slice(1)];
  if (equation.every(c => c === 0n)) return integerLattice([], dimension);
  const rows = addEquation([], equation);
  return rows ? integerLattice(rows, dimension) : null;
}

function splitExceptional(X, Y, x, y, report) {
  const handle = ([first, second, a, b], flipped) => {
    const floors = physicalFloors(first, a);
    const i = floors.findIndex((n, j) => n <= 6 && first.free[j]);
    if (i === -1) return false;
    const exponent = floors[i];
    const follow = (type, left, right) => flipped
      ? splitExceptional(second, type, right, left, report)
      : splitExceptional(type, second, left, right, report);
    const fixed = fixExponent(a[i], exponent, a[0].length - 1);
    if (fixed) {
      follow({ ...first, free: first.free.with(i, false) },
        specializeAffine(a, fixed), specializeAffine(b, fixed));
    }
    follow({ ...first, leaves: first.leaves.with(i, exponent + 12) }, a, b);
    return true;
  };
  if (handle([X, Y, x, y], false) || handle([Y, X, y, x], true)) return;
  report(refine(X, Y, x, y, true, true), X, Y);
}

function homogeneousKernel(rows, dimension) {
  let equations = [];
  for (const row of rows) {
    const form = [0n, ...row];
    if (substitute(equations, form, 1n).exponent.every(c => c === 0n)) continue;
    equations = addEquation(equations, form);
    assert(equations);
  }
  const { basis, dimension: free } = integerLattice(equations, dimension);
  return Array.from({ length: free }, (_, j) => basis.map(row => row[j + 1]));
}

const longStep = 36;
const chartFields = [19, 37].map(m => {
  const tables = [];
  for (let q = 2; q <= Math.min(11, m - 2); q++) {
    const colors = Array.from({ length: 4 }, (_, c) => q ** c % m);
    const total = colors.reduce(sum);
    const powers = [colors];
    for (let i = 1; i <= longStep; i++) {
      powers.push(powers.at(-1).map((a, c) => a * (total - colors[c]) % m));
    }
    tables.push(powers);
  }
  return { m, tables };
});

const fieldThirtySixCache = new Map();
function chartFieldKey(exponents) {
  const key = exponents.join();
  if (fieldThirtySixCache.has(key)) return fieldThirtySixCache.get(key);
  const result = chartFields.flatMap(({ m, tables }) => tables.map(powers => {
    let state = powers[exponents[0]];
    for (const e of exponents.slice(1)) {
      const total = state.reduce(sum);
      state = powers[e].map((a, c) => a * (total - state[c]) % m);
    }
    return state.reduce(sum) % m;
  })).join();
  fieldThirtySixCache.set(key, result);
  return result;
}

function liftThirtySix(x, y, phase) {
  const n = x.length;
  const columns = Array.from({ length: x[0].length }, (_, j) => x.map((row, i) => y[i][j] - row[j]));
  if (columns.some(col => col.some(c => c % 36n !== 0n))) return false;
  const saturated = homogeneousKernel(homogeneousKernel(columns, n), n);
  return Boolean(unitLiftingPrime(phase, Array.from({ length: n }, (_, i) => i), longStep,
    saturated, [37, 19, 13, 7]));
}

function chartByThirds({ x, y, polys, dimension }) {
  const moduli = polys.map(p => p.flatMap((row, i) => row.map((v, j) => [i, j, Number(mod(v, 3n))]))
    .filter(([, , c]) => c !== 0));
  const digits = [1, ...Array(dimension).fill(0)];
  for (let index = 0; index < 3 ** dimension; index++) {
    let n = index;
    for (let j = 1; j <= dimension; j++) {
      digits[j] = n % 3;
      n = Math.floor(n / 3);
    }
    if (moduli.some(poly => poly.reduce((s, [i, j, c]) => s + c * digits[i] * digits[j], 0) % 3 !== 0)) continue;
    const parameters = digits.slice(1).map(BigInt);
    const specialize = forms => forms.map(row => [evaluate(row, parameters), ...row.slice(1).map(c => 3n * c)]);
    const a = specialize(x), b = specialize(y);
    const phase = forms => forms.map(([c]) => Number(mod(c - 1n, 36n) + 1n));
    const A = phase(a), B = phase(b);
    if (chartFieldKey(A) !== chartFieldKey(B)) continue;
    if (liftThirtySix(a, b, A) || liftThirtySix(a, b.toReversed(), A)) continue;
    if (!chartLiftingObstruction(a, b, longStep, [], { primes: [37, 19, 13, 7] })) return false;
  }
  return true;
}

function oneInnerModThree(X, Y, x, y) {
  const along = (t, rows, minimum) =>
    t.leaves[1] === 1 && physicalFloors(t, rows).every((n, i) => i === 1 || n >= minimum);
  if (!along(X, x, 6) || !along(Y, y, 6) || !equalForms([x[0]], [y[0]])) return false;
  const r = y[2][0] + y[4][0] - x[3][0] - x[5][0];
  if (r % 3n !== 0n || (x[0][0] + 1n) % 3n === 0n) return false;
  if (equalForms([x[4]], [y[4]])) return true;
  const uMinusV = x[2][0] + x[4][0] - x[3][0] - x[5][0];
  return uMinusV % 3n === 0n && along(X, x, 7) && along(Y, y, 7);
}

const stats = { compared: 0, oddEnds: 0, oddEndpoint: 0, finite: 0, integer: 0, identical: 0, lifted: 0, refined: 0,
  parity: 0, parityCompatible: 0, parityRefined: 0, strengthened: 0, split: 0, inner: 0, thirds: 0, remaining: 0 };
const endings = {};
function record(result) {
  for (const [key, n] of Object.entries(result.outcomes)) endings[key] = (endings[key] ?? 0) + n;
}
const overdue = [];
function afterParity(X, Y, x, y) {
  everyParity(x, y, (a, b) => {
    stats.parity++;
    const both = addIRoot(X, Y, a, b);
    if (!both) return;
    stats.parityCompatible++;
    const [l, r] = both;
    const phase = phaseLeaves(X, l);
    if (equalForms(l, r) || equalForms(l, r.toReversed())
        || affinePairUnitLiftingPrime(phase, l, r) || affinePairUnitLiftingPrime(phase, l, r.toReversed())) {
      stats.parityRefined++;
      return;
    }
    const result = refine(X, Y, ...both, true);
    record(result);
    if (result.proved) {
      stats.parityRefined++;
      return;
    }
    for (const { x, y } of result.remainders) {
      const extra = refine(X, Y, x, y, true, true);
      record(extra);
      if (extra.proved) stats.strengthened++;
      else for (const { x, y } of extra.remainders) splitExceptional(X, Y, x, y, (final, S, T) => {
        record(final);
        if (final.proved) stats.split++;
        else {
          const remainder = [];
          for (const pending of final.remainders) {
            if (oneInnerModThree(S, T, pending.x, pending.y)) stats.inner++;
            else if (chartByThirds(pending)) stats.thirds++;
            else remainder.push(pending);
          }
          if (remainder.length > 0) {
            stats.remaining += remainder.length;
            const pending = { X: S.leaves, Y: T.leaves, freeX: S.free, freeY: T.free, remainder };
            overdue.push(pending);
            if (process.env.SIX_SPINE_TRACE_CHART) {
              console.log(JSON.stringify(pending, (_, v) => typeof v === 'bigint' ? v.toString() : v));
            }
          }
        }
      });
    }
  });
}

const progress = Number(process.env.SIX_SPINE_PROGRESS ?? 0);
for (const items of buckets.values()) {
  for (const [i, X] of items.entries()) for (const Y of items.slice(i)) {
    stats.compared++;
    if (progress > 0 && stats.compared % progress === 0) {
      console.log(JSON.stringify(stats));
    }
    if (oddEnds(X.leaves) && oddEnds(Y.leaves)) {
      stats.oddEnds++;
      continue;
    }
    if (oddEndpoint(X.leaves) || oddEndpoint(Y.leaves)) {
      stats.oddEndpoint++;
      continue;
    }
    if (!compatible(X, Y)) {
      stats.finite++;
      continue;
    }
    const [status, rows, count] = rationalSystem(columns(X), columns(Y));
    if (status !== 'survived') continue;
    const lattice = integerLattice(rows, count);
    if (!lattice) continue;
    stats.integer++;
    const [x, offset] = forms(X, lattice.basis, 0, lattice.dimension);
    const [y] = forms(Y, lattice.basis, offset, lattice.dimension);
    if (equalForms(x, y) || equalForms(x, y.toReversed())) {
      stats.identical++;
      continue;
    }
    if (affinePairUnitLiftingPrime(X.leaves, x, y)
        || affinePairUnitLiftingPrime(X.leaves, x, y.toReversed())) {
      stats.lifted++;
      continue;
    }
    if (lattice.dimension >= 5) {
      afterParity(X, Y, x, y);
      continue;
    }
    const main = refine(X, Y, x, y);
    record(main);
    if (main.proved) {
      stats.refined++;
      continue;
    }
    for (const { x, y } of main.remainders) afterParity(X, Y, x, y);
  }
}

let checks = 0, visited = 0;
const stride = Math.max(1, Math.floor(Object.values(typeCounts).reduce(sum, 0) / 96));
for (const items of buckets.values()) for (const t of items) {
  if (visited++ % stride !== 0 || checks >= 96) continue;
  const shifts = t.free.map((free, i) => free ? (i + checks) % 3 : 0);
  const leaves = t.leaves.map((n, i) => n + period * shifts[i]);
  const P = specialization(leaves.map(n => n + 1));
  assert.deepEqual(P.slice(0, 11), coefficientsThrough(t.words, leaves.map(BigInt), 10));
  assert.equal(P[12], twelfth(wordsThrough(leaves, 12), leaves.map(BigInt)));
  assert.deepEqual(fieldKey(t.leaves), fields.map(({ q, m }) => Number(
    P.reduceRight((a, b) => (BigInt(q) * a + b) % BigInt(m), 0n))));
  const [base, slopes] = columns(t);
  const degrees = shifts.filter((_, i) => t.free[i]);
  assert.deepEqual(data(leaves, t.words).affine, base.map((b, j) =>
    degrees.reduce((a, h, i) => a + BigInt(h) * slopes[i][j], b)));
  checks++;
}
console.log(JSON.stringify({ stats, endings, checks }));
if (overdue.length) console.dir(overdue.slice(0, 16), { depth: 6 });
assert.equal(stats.remaining, 0, 'Unresolved degree-eight charts');
