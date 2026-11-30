import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import { roots, signedJet, varianceDistance } from './check-four-long-spine.mjs';

function* simplex(dimension, budget, prefix = []) {
  if (prefix.length === dimension) {
    yield prefix;
    return;
  }
  for (let n = 0; n <= budget; n++) yield* simplex(dimension, budget - n, [...prefix, n]);
}

const bin2 = n => n * (n - 1n) / 2n;
const bin3 = n => n * (n - 1n) * (n - 2n) / 6n;
const weights = [1n, 2n, 2n, 2n, 2n, 1n];

function inspect(leaves) {
  const [, b, c, d, e, f] = leaves.map(BigInt);
  const A = 3n + c + e, B = b + d + f, T = A + B, h = b + e, K = 2n*h + c + d;
  const m5 = leaves.reduce((n, e, i) => n + (e === 5 ? weights[i] : 0n), 0n);
  const P = specialization(leaves.map(n => n + 1));
  assert.deepEqual(P.slice(9, 11), [2n, T + 11n]);
  assert.equal(P[11], bin2(A) + bin2(B) + 4n*T + 2n*K + 23n + A);
  const positive = 2n * (bin3(A) + bin3(B) + 2n*A*B + 21n*T + 3n*bin2(A) + 3n*bin2(B) + 32n)
    + K*K - 2n*K + (c-d)**2n - 4n*h;
  assert.equal(2n*P[12], positive + 2n*(bin2(A) + 2n*A + 2n*B + 19n + m5));
  const D = signedJet(leaves.map(BigInt), roots[0])[4], W = varianceDistance(leaves.map(BigInt), 6);
  assert.equal(2n*D - 13n*W, 2560n*h - 4480n*K + 2187n*T*T + 37402n*T - 21856n);
  return { P, A: Number(A), B: Number(B) };
}

const zero = [0n, 0n], one = [1n, 0n], omega = [0n, 1n], alpha = [1n, -1n];
const rho = [1n, 1n];
const add = ([a, b], [c, d]) => [a + c, b + d];
const scale = (n, [a, b]) => [n*a, n*b];
const mul = ([a, b], [c, d]) => [a*c - b*d, a*d + b*c - b*d];
const constant = a => [a, zero, zero, zero, zero, zero];
const plus = (a, b) => a.map((v, j) => add(v, b[j]));
const product = (a, b) => a.map((_, j) =>
  a.slice(0, j + 1).reduce((u, v, i) => add(u, mul(v, b[j-i])), zero));
function power(a, n) {
  let out = constant(one);
  for (let i = 0; i < n; i++) out = product(out, a);
  return out;
}
function inverse(a) {
  assert.deepEqual(a[0], one);
  const out = constant(one);
  for (let j = 1; j < out.length; j++) {
    for (let k = 1; k <= j; k++) out[j] = add(out[j], scale(-1n, mul(a[k], out[j-k])));
  }
  return out;
}
function divideAlpha(a) {
  return mul(a, [2n, 1n]).map(v => {
    assert.equal(v % 3n, 0n);
    return v / 3n;
  });
}

const q = [omega, alpha, zero, zero, zero, zero];
const q2 = power(q, 2), q3 = power(q, 3);
const G = plus(constant(one), plus(q2, q3)), F = plus(constant(one), plus(q, q2));
const H = plus(constant(one), plus(q, q3));
const inv = inverse(G.map(divideAlpha));
const R = product(H.map(divideAlpha), inv), U = product(F.map(divideAlpha), inv);
assert.deepEqual(R.slice(0, 3), [rho, zero, mul(scale(2n, alpha), rho)]);
assert.deepEqual(U.slice(0, 2), [zero, mul(alpha, omega)]);
const phases = Array.from({ length: 6 }, (_, j) => power(constant(rho), j)[0]);
const tailFactor = scale(-1n, power(constant(alpha), 5)[0]);

function tailCorrection(leaves) {
  let total = zero;
  for (const [i, e] of leaves.entries()) {
    if (e !== 5) continue;
    for (const left of i > 0 ? [1, 2] : [1]) for (const right of i < 5 ? [1, 2] : [1]) {
      let exponent = 0;
      for (let j = 0; j < 6; j++) {
        if (j === i) continue;
        const color = j < i ? 1 + (left + j - 1) % 2 : 1 + (right + j - i - 2) % 2;
        exponent += 2*color + (color === 2 ? leaves[j] : 0);
      }
      total = add(total, phases[exponent % 6]);
    }
  }
  return mul(tailFactor, total);
}

function compareCubic(leaves, {P, A, B}) {
  const pure = product(power(q, 9), plus(power(R, A), power(R, B)));
  const end = product(product(power(q, 10), power(U, 3)),
    plus(power(R, A - 3), product(q, power(R, B)))).map(c => scale(2n, c));
  const predicted = plus(pure, end);
  predicted[5] = add(predicted[5], tailCorrection(leaves));
  const actual = P.reduceRight((acc, coefficient) =>
    plus(product(acc, q), constant([coefficient, 0n])), constant(zero));
  assert.deepEqual(actual, product(predicted, power(G, A+B)));
}

let lowChecks = 0, rootChecks = 0;
for (let mask = 0; mask < 32; mask++) {
  const variable = Array.from({ length: 5 }, (_, i) => mask >> i & 1 ? [] : [i]).flat();
  for (const shift of simplex(variable.length, 3)) {
    const tail = Array(5).fill(5);
    for (const [j, i] of variable.entries()) tail[i] = 7 + 2*shift[j];
    const leaves = [3, ...tail], compare = inspect(leaves);
    lowChecks++;
    if (shift.every(v => v === 0)) {
      compareCubic(leaves, compare);
      rootChecks++;
    }
  }
}

let directionChecks = 0;
for (const u of [0, 1]) for (const v of [0, 1]) for (const boundary of [0, 1]) {
  const dimension = 1 + (1-u) + 2*(1-v) + (1-boundary);
  for (const row of simplex(dimension, 4)) {
    let i = 0;
    const z = 2 + 2*row[i++], d = u ? 5 : 7 + 2*row[i++];
    const e = v ? 5 : 7 + 2*row[i++], b = v ? 5 + z : 7 + z + 2*row[i++];
    const f = boundary ? 5 : 7 + 2*row[i++];
    const left = inspect([3, b, d+z, d, e, f]), right = inspect([3, b-z, d, d+z, e+z, f]);
    assert.equal(left.P[12], right.P[12]);
    const g = b - e - z, difference = -z*(2*g - 1) + u*(4 - f - g) + v*(f - 4);
    assert.equal(right.P[13] - left.P[13], BigInt(difference));
    assert.notEqual(difference, 0);
    directionChecks++;
  }
}
console.log({ lowChecks, rootChecks, directionChecks });
