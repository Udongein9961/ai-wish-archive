import assert from 'node:assert/strict';
import { roots, signedJet } from './check-four-long-spine.mjs';
import { specialization } from './coloring-polynomial.mjs';
import { signedFourthAffineConsequences, signedFourthSeries } from './six-spine-signed-higher-jet.mjs';

const zero = [0n, 0n], one = [1n, 0n];
const add = ([a, b], [c, d]) => [a+c, b+d];
const mul = ([a, b], [c, d]) => [a*c - b*d, a*d + b*c];
const phases = [one, [0n, 1n], [-1n, 0n], [0n, -1n]];

function direct(P, root) {
  return P.reduceRight((out, coefficient) => out.map((value, i) =>
    add(mul(phases[root], value), i === 0 ? [coefficient, 0n] : out[i-1])),
    [zero, zero, zero, zero, zero]);
}

let directChecks = 0, rng = 20261130;
const next = n => ((rng = (1664525*rng + 1013904223) >>> 0) >>> 8) % n;
for (let trial = 0; trial < 128; trial++) {
  const leaves = Array.from({ length: 6 }, () => 3 + next(48)).map((n, i) =>
    i === trial % 6 ? 3 + trial % 3 : n);
  const P = specialization(leaves.map(n => n+1)), counts = leaves.map(BigInt);
  for (const root of [1, 2]) {
    const result = signedFourthSeries(counts, root);
    assert.deepEqual(result, direct(P, root));
    assert.deepEqual(result.slice(0, 3).flat(), signedJet(counts, roots[2-root]));
    directChecks++;
  }
}

const x = [
  [4,0,0,0,0], [4,0,0,0,0], [-1,-12,0,0,0], [-1,-12,12,-12,0],
  [16,12,12,0,0], [16,12,0,12,12],
].map(row => row.map(BigInt));
const y = [
  [4,0,0,0,0], [4,0,12,-12,0], [11,0,12,0,12], [11,0,0,12,-12],
  [4,0,0,0,0], [4,0,0,0,12],
].map(row => row.map(BigInt));
const equations = signedFourthAffineConsequences(x, y);
assert.deepEqual(equations, [[1n,1n,0n,1n,0n], [0n,0n,0n,0n,1n]]);
const minEnd = 16n;
const effectiveEnd = y[5].map((value, i) => value - y[5][4]*equations[1][i]);
assert(effectiveEnd.slice(1).every(v => v === 0n) && effectiveEnd[0] < minEnd);
assert.deepEqual(signedFourthAffineConsequences(x, x), []);
assert.deepEqual(signedFourthAffineConsequences(x, x.toReversed()), []);
console.log({ directChecks, impossibleAffineCharts: 1, identityChecks: 2 });
