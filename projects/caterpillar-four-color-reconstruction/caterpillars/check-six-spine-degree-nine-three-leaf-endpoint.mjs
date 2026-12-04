import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import { roots, signedJet, varianceDistance } from './check-four-long-spine.mjs';
import { coefficientsThrough, wordsThrough } from './six-spine-coefficient-data.mjs';

const stencil = wordsThrough([3, 7, 7, 7, 7, 7], 13);
const stats = { quadraticChecks: 0, lowChecks: 0, fullChecks: 0 };

function leaves([A, B, K, h, z]) {
  const c = (K + z)/2n - h, d = (K - z)/2n - h;
  const e = A - 3n - c, b = h - e, f = B - b - d;
  return [3n, b, c, d, e, f];
}

function* simplex(dimension, degree, prefix = []) {
  if (prefix.length === dimension) {
    yield prefix;
    return;
  }
  for (let n = 0n; n <= degree; n++) yield* simplex(dimension, degree - n, [...prefix, n]);
}

for (const [base, intercept] of [[[27n, 39n, 72n, 24n, 0n], 886n],
  [[39n, 27n, 72n, 24n, 12n], 838n]]) {
  function statistics(p) {
    const x = leaves(p), [, , , h, z] = p;
    return [varianceDistance(x, 6), signedJet(x, roots[0])[4], signedJet(x, roots[1])[4], z*z-4n*h];
  }
  for (const t of simplex(5, 2n)) {
    const p = base.map((n, i) => n+24n*t[i]);
    const q = p.with(3, base[3]).with(4, base[4]);
    const [A, B, K, h] = p;
    const ref = statistics(q);
    const [W, D, I, Z] = statistics(p).map((v, i) => v-ref[i]);
    assert.equal(249n*W-234n*D+12n*I-48168n*Z,
      288n*(intercept-154n*A+171n*B-5n*K)*(h-q[3]));
    stats.quadraticChecks++;
  }
}

const low = p => coefficientsThrough(stencil, leaves(p), 13);
for (const [A, B, k, h, z] of simplex(5, 4n)) {
  const p = [A, B, 2n*k, h, 2n*z], q = low(p), ref = low([A, B, 2n*k, 0n, 0n]);
  assert.equal(q[9], 2n);
  assert.equal(q[10], A+B+11n);
  assert.equal(q[11]-low([A, B, 0n, 0n, 0n])[11], 4n*k);
  assert.equal(2n*(q[12]-ref[12]), 4n*z*z-4n*h);
  assert.equal(q[13]-low(p.with(4, -2n*z))[13], 2n*z*(11n-4n*A+4n*k-2n*h));
  stats.lowChecks++;
}

for (const [a, b, k, h, z] of simplex(5, 2n)) {
  const p = [57n+a, 75n+b, 144n+2n*k, 48n+h, 2n*z];
  const x = leaves(p), y = leaves(p.with(4, -2n*z));
  assert(x.concat(y).every((e, i) => i%6 === 0 || e >= 7n));
  const F = specialization(x.map(e => Number(e+1n))), G = specialization(y.map(e => Number(e+1n)));
  assert.deepEqual(F.slice(0, 13), low(p).slice(0, 13));
  assert.equal(F[13]-G[13], 2n*z*(11n-4n*p[0]+2n*p[2]-2n*p[3]));
  stats.fullChecks++;
}
console.log(stats);
