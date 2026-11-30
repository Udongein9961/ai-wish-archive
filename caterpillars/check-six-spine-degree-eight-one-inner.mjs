import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';

function* simplex(dimension, budget, prefix = []) {
  if (prefix.length === dimension) {
    yield prefix;
    return;
  }
  for (let n = 0; n <= budget; n++) yield* simplex(dimension, budget - n, [...prefix, n]);
}

let checks = 0;
for (const [a, c, d, e, f] of simplex(5, 3)) {
  const [A, C, D, E, F] = [a, c, d, e, f].map(n => BigInt(6 + n));
  const u = C + E, v = D + F, S = u + v, P = u * v;
  const poly = specialization([A, 1n, C, D, E, F].map(n => Number(n) + 1));
  assert.equal(2n * poly[10], 4n * D - 2n * P + 10n * A + 4n * E + S * S + 11n * S + 74n);
  assert.equal(6n * poly[11],
    6n * D * D + 6n * (2n * E + 3n) * D + 6n * (A + 1n) * u - (3n * S + 12n) * P
      + 9n * A * A + 12n * A * S + 135n * A + 6n * E * E + 18n * E
      + S ** 3n + 12n * S * S + 149n * S + 432n);
  checks++;
}

let twelfth = 0;
for (const [a, c, d, e, f, t] of simplex(6, 4)) {
  const [A, C, D, E, F, T] = [8 + a, 13 + c, 13 + d, 8 + e, 8 + f, 1 + t].map(BigInt);
  const u = C + E, v = D + F, h = D + E;
  const at = leaves => specialization(leaves.map(n => Number(n) + 1))[12];
  const first = at([A, 1n, C, D, E, F]);
  const second = at([A, 1n, C - T, D - T, E + T, F + T]);
  assert.equal(second - first, T * (3n * (2n * E + T - h) + v - u - 2n));
  twelfth++;
}
console.log({ checks, twelfth });
