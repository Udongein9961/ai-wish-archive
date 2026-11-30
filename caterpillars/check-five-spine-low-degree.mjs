import assert from 'node:assert/strict';
import { pathToFileURL } from 'node:url';
import { specialization } from './coloring-polynomial.mjs';
import {
  evaluate, fieldValues, integerLattice, leadingTerms, moduli, normalizedJet, permitsResidue,
  quadraticCoefficients, rationalSystem, roots, signedJet, varianceDifference
} from './check-four-long-spine.mjs';
import { gcd } from './verify-seven-mark-energy.mjs';

const cutoff = 4;
const period = 12;
const oddSites = [0, 2, 4];
const zeroForms = n => Array(n).fill(0n);
const variableSites = leaves => oddSites.filter(i => leaves[i] >= cutoff);
const asSpine = ([a, c, e]) => [a, 0n, c, 0n, e];

function comparisonData(leaves) {
  const order = leaves.reduce((sum, e) => sum + e, 5);
  const cubic = normalizedJet(leaves).flat();
  const unitJets = roots.map(root => signedJet(leaves.map(BigInt), root));
  const key = [order % period, ...leadingTerms(leaves), ...cubic.slice(0, 4),
    ...unitJets.flatMap(jet => jet.slice(0, 2)), ...fieldValues(leaves)].join();
  const affine = [BigInt(order), ...cubic.slice(4), ...unitJets.flatMap(jet => jet.slice(2, 4))];
  return { key, affine };
}

function leafForms(leaves, basis, offset) {
  const sites = variableSites(leaves);
  const forms = leaves.map((e, i) => {
    const form = sites.includes(i) ? basis[offset++].map(x => BigInt(period) * x) :
      zeroForms(basis[0]?.length ?? 1);
    form[0] += BigInt(e);
    return form;
  });
  return [forms, offset];
}

function equalForms(left, right) {
  return left.every((form, i) => form.every((x, j) => x === right[i][j]));
}

function signedSecond(leaves) {
  return roots.flatMap(root => signedJet(leaves, root).slice(4));
}

function modularObstruction(left, right, dimension) {
  const polys = quadraticCoefficients(params => {
    const x = left.map(form => evaluate(form, params));
    const y = right.map(form => evaluate(form, params));
    const xJet = signedSecond(x), yJet = signedSecond(y);
    return [varianceDifference(x, y), ...xJet.map((c, i) => c - yJet[i])];
  }, dimension);
  return moduli.find(modulus => !permitsResidue(polys, modulus, dimension));
}

// Twice the quotient of Q(v+t*d)-Q(v) by t, expressed in u=2*v+t*d.
function directionalQuotient(poly, direction) {
  const row = zeroForms(direction.length + 1);
  for (let i = 0; i < direction.length; i++) {
    row[0] += 2n * poly[0][i + 1] * direction[i];
    row[i + 1] += 2n * poly[i + 1][i + 1] * direction[i];
    for (let j = i + 1; j < direction.length; j++) {
      row[i + 1] += poly[i + 1][j + 1] * direction[j];
      row[j + 1] += poly[i + 1][j + 1] * direction[i];
    }
  }
  return row;
}

function rankOneCertificate(leaves, left, right, dimension, allowFixedCenter = true) {
  const sites = variableSites(leaves);
  if (dimension !== sites.length + 1) {
    assert.equal(dimension, 5);
    assert.equal(sites.length, 3);
    return 'rankTwo';
  }

  assert(sites.every(i => left[i][0] === right[i][0]));
  const differences = Array.from({ length: dimension }, (_, j) =>
    sites.map(i => (right[i][j + 1] - left[i][j + 1]) / BigInt(period)));
  const nonzero = differences.find(col => col.some(x => x !== 0n));
  assert(nonzero);
  const divisor = nonzero.reduce(gcd, 0n);
  const direction = nonzero.map(x => x / divisor);
  const pivot = direction.findIndex(x => x !== 0n);
  assert(differences.every(col => direction.every((x, i) => x * col[pivot] === direction[pivot] * col[i])));
  if (allowFixedCenter && (!sites.includes(2) || direction[sites.indexOf(2)] === 0n)) return 'centerFixed';

  const invariants = quadraticCoefficients(params => {
    const w = leaves.map(BigInt);
    sites.forEach((site, j) => w[site] += BigInt(period) * params[j]);
    const p6 = specialization(w.map(e => Number(e) + 1))[6];
    return [varianceDifference(w, zeroForms(5)), p6, ...signedSecond(w)];
  }, sites.length);
  const rows = invariants.map(poly => directionalQuotient(poly, direction));
  const columns = Array.from({ length: sites.length + 1 }, (_, i) => rows.map(row => row[i]));
  const [result] = rationalSystem([columns[0], columns.slice(1)], [zeroForms(rows.length), []]);
  assert(['inconsistent', 'negative', 'noninteger'].includes(result), 'Surviving directional quotient');
  return result;
}

const rankTwo = [
  { leaves: [6, 0, 6, 0, 6], coefficients: [301, 163, 147, 163, 54, 54, 54, 36, 60, 36] },
  { leaves: [6, 0, 12, 0, 12], coefficients: [-163, -81, -17, -33, -18, -18, -18, -12, -36, 36] },
  { leaves: [12, 0, 6, 0, 12], coefficients: [61, 59, -5, 59, 6, 6, 6, -12, 60, -12] }
];

function rankTwoJetChecks() {
  const points = [[0, 0, 0]];
  for (let i = 0; i < 3; i++) {
    points.push(Array.from({ length: 3 }, (_, j) => i === j ? 1 : 0));
    points.push(Array.from({ length: 3 }, (_, j) => i === j ? 2 : 0));
    for (let j = i + 1; j < 3; j++) {
      points.push(Array.from({ length: 3 }, (_, k) => k === i || k === j ? 1 : 0));
    }
  }
  for (const { leaves, coefficients } of rankTwo) for (const point of points) {
    const [a, c, e] = oddSites.map((i, j) => BigInt(leaves[i] + period * point[j]));
    const monomials = [1n, a, c, e, a * a, c * c, e * e, a * c, a * e, c * e];
    const expected = monomials.reduce((sum, m, i) => sum + m * BigInt(coefficients[i]), 0n);
    const spine = asSpine([a, c, e]);
    assert.equal(signedJet(spine, roots[1])[4], expected);
    // Re P''(i)/2 receives terms q^j only when j is even.
    const full = specialization(spine.map(v => Number(v) + 1));
    const actual = full.reduce((sum, coefficient, j) => {
      if (j < 2 || j % 2 !== 0) return sum;
      const phase = j % 4 === 2 ? 1n : -1n;
      return sum + phase * coefficient * BigInt(j * (j - 1) / 2);
    }, 0n);
    assert.equal(actual, expected);
    const total = a + c + e;
    assert.equal(full[6], 6n * total + 13n + [a, c, e].reduce((sum, x) => sum + x * (x - 1n) / 2n, 0n));
  }
  return points.length * rankTwo.length;
}

function verify() {
  const buckets = new Map();
  const maximumRepresentative = cutoff + period - 1;
  for (let a = 1; a <= maximumRepresentative; a++) {
    for (let c = 0; c <= maximumRepresentative; c++) {
      for (let e = a; e <= maximumRepresentative; e++) {
        const leaves = [a, 0, c, 0, e];
        const { key, affine } = comparisonData(leaves);
        const slopes = variableSites(leaves).map(i => {
          const shifted = leaves.slice();
          shifted[i] += period;
          return comparisonData(shifted).affine.map((x, j) => x - affine[j]);
        });
        const bucket = buckets.get(key) ?? [];
        bucket.push([leaves, [affine, slopes]]);
        buckets.set(key, bucket);
      }
    }
  }

  const stats = {
    types: [...buckets.values()].reduce((n, bucket) => n + bucket.length, 0),
    keys: buckets.size, compared: 0, rational: 0, integral: 0, identity: 0,
    modular: 0, centerFixed: 0, inconsistent: 0, negative: 0, noninteger: 0, rankTwo: 0
  };
  const lastCases = [];
  for (const bucket of buckets.values()) {
    for (let i = 0; i < bucket.length; i++) for (let j = i; j < bucket.length; j++) {
      const [left, A] = bucket[i], [right, B] = bucket[j];
      stats.compared++;
      const [result, rows, count] = rationalSystem(A, B);
      if (result !== 'survived') continue;
      stats.rational++;
      const chart = integerLattice(rows, count);
      if (!chart) continue;
      stats.integral++;

      const { basis, dimension } = chart;
      const [leftForms, offset] = leafForms(left, basis, 0);
      const [rightForms] = leafForms(right, basis, offset);
      if (equalForms(leftForms, rightForms) || equalForms(leftForms, rightForms.toReversed())) {
        stats.identity++;
      } else if (i !== j) {
        assert(modularObstruction(leftForms, rightForms, dimension), 'Surviving cross-type lattice');
        stats.modular++;
      } else {
        const outcome = rankOneCertificate(left, leftForms, rightForms, dimension);
        if (outcome === 'rankTwo') lastCases.push(left.join());
        stats[outcome]++;
      }
    }
  }
  assert.deepEqual(lastCases.sort(), rankTwo.map(({ leaves }) => leaves.join()).sort());
  return { ...stats, independentChecks: rankTwoJetChecks() };
}

export { comparisonData, cutoff, equalForms, leafForms, modularObstruction, period, rankOneCertificate, variableSites };

if (process.argv[1] && import.meta.url === pathToFileURL(process.argv[1]).href) {
  console.log(JSON.stringify(verify()));
}
