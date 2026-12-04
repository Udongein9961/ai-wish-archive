import assert from 'node:assert/strict';
import {
  evaluate, leadingTerms, moduli, periodicFingerprint, permitsResidue, quadraticCoefficients, roots, signedJet,
  varianceDifference, verify,
} from './check-four-long-spine.mjs';
import { cubicQuadraticSeries } from './cubic-quadratic-jet.mjs';
import { fieldThirteen } from './six-spine-coefficient-data.mjs';
import { chartLiftingObstruction } from './leaf-exponent-chart-lifting.mjs';
import { refineQuadraticChart } from './quadratic-affine-refinement.mjs';

const cutoff = 5;
const extraPeriodicKey = periodicFingerprint([[9, 2], [16, 7], [49, 44]], cutoff);
const zero = [0n, 0n], one = [1n, 0n];
const q = [[0n, 1n], [1n, -1n], zero, zero, zero];
const add = ([a, b], [c, d]) => [a + c, b + d];
const multiply = ([a, b], [c, d]) => [a*c - b*d, a*d + b*c - b*d];
const product = (X, Y) => X.map((_, i) =>
  X.slice(0, i + 1).reduce((sum, x, j) => add(sum, multiply(x, Y[i-j])), zero));
const constant = x => [x, zero, zero, zero, zero];
const q2 = product(q, q), q3 = product(q2, q);
const G = q2.map((x, i) => add(add(x, q3[i]), i === 0 ? one : zero));
const power = n => Array.from({ length: n }).reduce(acc => product(acc, G), constant(one));
const residue = (x, m) => (x % m + m) % m;

function parityShift(forms, bits) {
  return forms.map(row => [evaluate(row, bits), ...row.slice(1).map(c => 2n*c)]);
}

function fieldPhase(forms, representatives) {
  return fieldThirteen(forms.map(([base], i) =>
    representatives[i] < cutoff ? representatives[i] : Number(residue(base - 1n, 12n)) + 1));
}

function residuesFail(polys, dimension) {
  return moduli.some(m => (dimension <= 4 || m <= 4) && !permitsResidue(polys, m, dimension));
}

const nextBounds = new Map();
for (let code = 0; code < cutoff**6; code++) {
  const leaves = Array.from({ length: 6 }, (_, i) => 1 + Math.floor(code / cutoff**i) % cutoff);
  const [degree, first, next] = leadingTerms(leaves);
  if (degree !== 8) continue;
  const order = leaves.reduce((sum, e) => sum + e, 6);
  const slopes = leaves.flatMap((e, i) => e === cutoff ? [leadingTerms(leaves.with(i, e + 1))[2] - next] : []);
  const bounds = nextBounds.get(first) ?? Array(first + 1).fill(Infinity);
  for (let k = 0; k < bounds.length; k++) {
    bounds[k] = Math.min(bounds[k], slopes.some(v => v < k) ? -Infinity : next - k*order);
  }
  nextBounds.set(first, bounds);
}

const lengths = process.argv.length > 2 ? process.argv.slice(2).map(Number) : [7, 8, 9, 10, 11, 12];
const shortTemplates = [0, 1, 2].map(i => Array(6).fill(-1).with(i, 1));
for (const length of lengths) {
  assert(Number.isInteger(length) && length >= 7 && length <= 12);
  const scale = power(length - 6);
  const stats = { integer: 0, variance: 0, parity: 0, mod13: 0, signedValue: 0, refined: 0, open: 0 };
  const outcomes = {}, examples = [];
  console.log(JSON.stringify({ start: length }));
  const report = verify(length, {
    shorterLength: 6, minimum: 8, maximum: 8, cutoff, refineKey: true, shortTemplates, compactLong: true,
    extraPeriodicKey,
    onProgress(stage, { shorterTypes, longerTypes, affineComparisons }) {
      console.log(JSON.stringify({ length, stage, shorterTypes, longerTypes, affineComparisons, ...stats }));
    },
    canCompete(rep, [, first, next], _sites, slopes) {
      const bounds = nextBounds.get(first);
      if (!bounds) return false;
      const order = rep.reduce((sum, e) => sum + e, rep.length);
      const maxSlope = Math.max(0, ...slopes);
      return !bounds.some((lower, k) => k >= maxSlope && next - k*order < lower);
    },
    onLattice(leftRep, rightRep, { dimension }, [left, right]) {
      stats.integer++;
      const variance = quadraticCoefficients(params => [varianceDifference(
        left.map(row => evaluate(row, params)), right.map(row => evaluate(row, params)))], dimension);
      if (residuesFail(variance, dimension)) {
        stats.variance++;
        return;
      }
      const leftFree = leftRep.map(e => e >= cutoff), rightFree = rightRep.map(e => e >= cutoff);
      for (let mask = 0; mask < 2**dimension; mask++) {
        stats.parity++;
        const bits = Array.from({ length: dimension }, (_, i) => BigInt((mask >> i) & 1));
        const l = parityShift(left, bits), r = parityShift(right, bits);
        const A = fieldPhase(l, leftRep), B = fieldPhase(r, rightRep);
        if (A.some((x, i) => x !== B[i])) {
          stats.mod13++;
          continue;
        }
        const N = signedJet(l.map(row => row[0]), roots[1]), M = signedJet(r.map(row => row[0]), roots[1]);
        if (N[0] !== M[0] || N[1] !== M[1]) {
          stats.signedValue++;
          continue;
        }
        const result = refineQuadraticChart(l, r, {
          lowerLeft: leftRep,
          lowerRight: rightRep,
          invariantDifference: (a, b) => {
            const A = product(scale, cubicQuadraticSeries(a, leftRep, leftFree, 4)).at(4);
            const B = cubicQuadraticSeries(b, rightRep, rightFree, 4).at(4);
            return [varianceDifference(a, b), ...A.map((x, i) => x - B[i]), ...roots.flatMap(root => {
              const x = signedJet(a, root), y = signedJet(b, root);
              return x.map((n, i) => n - y[i]);
            })];
          },
          extraObstruction: (a, b, polys) => Boolean(chartLiftingObstruction(a, b, 12, polys)),
        });
        for (const [key, count] of Object.entries(result.outcomes)) outcomes[key] = (outcomes[key] ?? 0) + count;
        if (result.proved) stats.refined++;
        else {
          stats.open += result.remainders.length;
          if (examples.length < 8) examples.push({ leftRep, rightRep, examples: result.remainders.slice(0, 2) });
        }
      }
    },
  });
  console.log(JSON.stringify({ length, ...report, ...stats, outcomes }));
  if (examples.length) console.log(JSON.stringify(examples, (_, x) => typeof x === 'bigint' ? String(x) : x));
  assert.equal(stats.open, 0);
}
