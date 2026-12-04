import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import { varianceDistance } from './check-four-long-spine.mjs';
import { coefficientsThrough, wordsThrough } from './six-spine-coefficient-data.mjs';

const stencil = wordsThrough([7, 2, 7, 7, 7, 7], 12);
assert(stencil.every(({ word }) => word.every((c, i) => c > 0 || i === 1)));

function* simplex(dimension, degree, prefix = []) {
  if (prefix.length === dimension) {
    yield prefix;
    return;
  }
  for (let n = 0n; n <= degree; n++) yield* simplex(dimension, degree - n, [...prefix, n]);
}

function leaves(a, A, B, c = 0n, z = 0n) {
  return [a, 2n, c, c + z, A - a - c, B - 2n - c - z];
}

const at = x => coefficientsThrough(stencil, x, 12);
let checks = 0, fullChecks = 0, swapChecks = 0;
for (const [a, A, B, c, z] of simplex(5, 3n)) {
  const base = at(leaves(a, A, B)), swappedBase = at(leaves(a, B, A));
  const q = at(leaves(a, A, B, c, z));
  const w = A - B;
  assert.equal(q[9], 4n);
  assert.equal(q[10], 2n*(A+B) - a + 20n);
  assert.equal(q[11] - base[11], 4n*z);
  assert.equal(swappedBase[11] - base[11], (a - 8n)*w);
  assert.equal(q[12] - base[12], 2n*c + 2n*z*z + 6n*z + 4n*(A-a)*z);
  assert.equal(2n*(swappedBase[12] - base[12]),
    -w*(-a*(A+B) + 8n*(A+B) + a*a - 16n*a + 18n));
  checks++;
}

for (const [a, c, d, e, f] of simplex(5, 3n)) {
  const x = [a+7n, 2n, c+8n, d+9n, e+10n, f+11n];
  const full = specialization(x.map(v => Number(v+1n)));
  assert.deepEqual(full.slice(0, 13), at(x));
  fullChecks++;
}

const phase = [14n, 2n, 7n, 7n, 14n, 14n];
const active = [0, 2, 3, 4, 5];
for (const t of simplex(5, 3n)) {
  const x = phase.map((n, i) => i === 1 ? n : n+24n*t[active.indexOf(i)]);
  const [a, b, c, d, e, f] = x;
  const A = a+c+e, B = b+d+f, w = A-B, z = d-c;
  const C = -(a-4n)*(a-8n)*w - 4n*a*a + 8n*a*z + 12n*a - 32n*z - 24n;
  assert.equal(w*C % 16n, 0n);
  const y = leaves(a, B, A, c+w*C/16n, z-w*(a-8n)/4n);
  assert.deepEqual(at(x), at(y));
  if (w !== 0n) {
    const balance = 256n*(varianceDistance(y, 6) - varianceDistance(x, 6));
    assert.equal(balance % w, 0n);
    assert.equal((balance/w % 3n + 3n) % 3n, 1n);
    swapChecks++;
  }
}
console.log({ checks, fullChecks, swapChecks });
