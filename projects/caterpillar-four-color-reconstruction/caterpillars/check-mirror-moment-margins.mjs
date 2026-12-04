import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import { scaledDistanceValue } from './negative-three-shape-inversion.mjs';

const power = i => (-3n) ** BigInt(i);
function valuation(n) {
  if (n === 0n) return Infinity;
  let exponent = 0;
  while (n % 3n === 0n) {
    n /= 3n;
    exponent++;
  }
  return exponent;
}

const reverse = x => x.map(u => x.at(-1) - u).reverse();
const difference = (x, y) => x.map((coefficient, i) => coefficient - y[i]);
const evaluate = coefficients => coefficients.reduce(
  (sum, coefficient, i) => sum + coefficient * power(i), 0n);

function shapeData(x) {
  const H = x.at(-1);
  const position = Array(H + 1).fill(0n);
  const distance = Array(H + 1).fill(0n);
  const four = Array(H + 1).fill(0n);
  const three = Array(H + 1).fill(0n);
  const pair = Array(H + 1).fill(0n);
  for (const a of x) {
    position[a] = 1n;
    for (const b of x) {
      const gap = Math.abs(a - b);
      if (a < b) distance[gap]++;
      pair[gap] += BigInt(2 * gap + 1);
      for (const c of x) {
        three[Math.max(a, b, c) - Math.min(a, b, c)]++;
        for (const d of x) {
          const [u, v, w, y] = [a, b, c, d].sort((left, right) => left - right);
          four[v - u + y - w] += 25n;
          four[y - u] += 16n;
        }
      }
    }
  }
  return { position, distance, four, three, pair };
}

function weightedDirection(x, y, d) {
  const H = x.at(-1);
  const lambda = i => 6n * d * BigInt(2 * i + 1) - 19n;
  const value = marks => marks.reduce((sum, u, i) => sum + lambda(i) * power(H - u), 0n);
  return value(x) - value(y);
}

function literalFourth(x, L, R, part) {
  const H = x.at(-1);
  const N = 4 * (H + L + R + 1) + (part - 4) * x.length;
  const marks = new Set(x.map(u => u + L));
  const coefficients = specialization(Array.from({ length: H + L + R + 1 },
    (_, i) => marks.has(i) ? part : 4));
  return coefficients.reduce((sum, coefficient, i) =>
    sum + coefficient * BigInt(2 * i - 3 * N) ** 4n, 0n);
}

let pairChecks = 0;
let homometric = 0;
let convolutionChecks = 0;
let marginChecks = 0;
let literalChecks = 0;
let residueChecks = 0;
let rankChecks = 0;

function verifyPair(x, y, checkLiteral = false) {
  const H = x.at(-1);
  const X = shapeData(x);
  const Y = shapeData(y);
  const partnersX = X.position.slice().reverse();
  const partnersY = Y.position.slice().reverse();
  const maskX = difference(X.position, partnersX);
  const maskY = difference(Y.position, partnersY);
  const j = maskX.findIndex(value => value !== 0n);
  const e = maskX.findIndex((value, i) => value !== maskY[i]);
  const k = X.position.findIndex((value, i) =>
    value + partnersX[i] !== Y.position[i] + partnersY[i]);
  assert.ok(e > 0 && e <= (H - 1) / 2);
  assert.ok(difference(X.position, Y.position).slice(0, e).every(u => u === 0n));
  assert.ok(difference(X.position, Y.position).slice(H - e + 1).every(u => u === 0n));
  assert.notEqual(X.position[e], Y.position[e]);
  assert.notEqual(X.position[H - e], Y.position[H - e]);
  const aligned = maskX[j] === maskY[j];
  if (aligned) assert.equal(k, j + e);
  else assert.equal(e, j);
  assert.ok(k < Math.floor(H / 2));
  const exteriorImbalance = maskX.slice(0, e).reduce((sum, value) => sum + value, 0n);
  const boundaryConstant = weightedDirection(x, y, 0n) +
    weightedDirection(reverse(x), reverse(y), 0n);

  const D = difference(X.distance, Y.distance);
  const A4 = difference(X.four, Y.four);
  const S = difference(X.three, Y.three);
  const T2 = difference(X.pair, Y.pair);
  const dValue = evaluate(D);
  const a = valuation(dValue);
  const a4 = evaluate(A4.slice().reverse());
  const s = evaluate(S.slice().reverse());
  const t2 = evaluate(T2.slice().reverse());
  assert.equal(a4 % 12n, 0n);
  assert.ok(valuation(s) >= e + 1);
  assert.ok(valuation(t2) >= e);
  assert.equal(A4[H], 0n);
  const K = evaluate(X.position) * evaluate(partnersX);
  assert.equal((a4 / 12n - 50n * K * dValue) % power(e), 0n);
  // Compare polynomial coefficients, independently of evaluation at negative three.
  const cross = Array(e).fill(0n);
  for (let l = 0; l < e; l++)
    for (let r = 0; l + r < e; r++)
      cross[l + r] += X.position[l] * partnersX[r];
  for (let h = 0; h < e; h++) {
    let coefficient = 0n;
    for (let gap = 1; gap <= h; gap++) coefficient += D[gap] * cross[h - gap];
    assert.equal(A4[H - h], 600n * coefficient);
    convolutionChecks++;
  }

  const sameDistances = D.every(u => u === 0n);
  if (sameDistances) homometric++;

  for (const delta of [-1n, 1n, 3n, 5n, 9n, 15n, 27n, 243n, 6561n]) {
    const v = valuation(delta);
    const internal = delta ** 3n * a4 - 384n * delta ** 2n * s - 576n * delta * t2;
    const internalValuation = valuation(internal) - 2; // 144 times p^(-H) normalizes I.
    const lower = Math.min(3 * v - 1 + Math.min(a, e), v + e);
    assert.ok(internalValuation >= lower);
    if (a < e && a <= e - 2 * v) assert.equal(internalValuation, 3 * v - 1 + a);
    const left = weightedDirection(x, y, delta);
    const right = weightedDirection(reverse(x), reverse(y), delta);
    assert.equal(valuation(left), e);
    assert.equal(valuation(right), e);
    if (aligned && v >= j) assert.equal(valuation(left + right), k);
    let equalBoundaryDeficit = Infinity;
    if (aligned && exteriorImbalance % 3n !== 0n) {
      const weights = (left + right - boundaryConstant) / (6n * delta);
      const leadingRank = -2n * maskX[e] * exteriorImbalance;
      assert.equal((weights / power(e) - leadingRank) % 3n, 0n);
      equalBoundaryDeficit = Math.min(k, e + v + 1);
      if (j === v + 1) {
        const unit = delta / (3n ** BigInt(v));
        const leading = ((-1n) ** BigInt(j)) * unit * exteriorImbalance + maskX[j];
        if (leading % 3n === 0n) {
          assert.ok(valuation(left + right) > k);
          equalBoundaryDeficit = Infinity;
        }
      }
      if (equalBoundaryDeficit !== Infinity)
        assert.equal(valuation(left + right), equalBoundaryDeficit);
      rankChecks++;
    }
    for (let U = 0; U <= H; U++) {
      for (const V of new Set([U, Math.max(0, U - 1), 0])) {
        const boundary = left + power(U - V) * right;
        const normalized = 144n * boundary + power(U + 1) * internal;
        if (U > V) {
          assert.equal(valuation(boundary), e);
          if (U >= e - 3 * v || sameDistances) assert.notEqual(normalized, 0n);
          if (v === 0 && a < e && U === e - a) {
            const leading = left / power(e) + delta * dValue / power(a);
            assert.equal((normalized / (9n * power(e)) - leading) % 3n, 0n);
            residueChecks++;
          }
          if (normalized === 0n && v === 0) {
            assert.ok(a < e);
            assert.equal(U, e - a);
            const leftCoefficient = left / power(e);
            const rightCoefficient = right / power(e);
            assert.equal((rightCoefficient + leftCoefficient) % 3n, 0n);
            assert.equal((leftCoefficient + delta * dValue / power(a)) % 3n, 0n);
          }
        } else if (aligned && v >= j && (U >= k - 3 * v || sameDistances)) {
          assert.notEqual(normalized, 0n);
        }
        if (U === V && U >= equalBoundaryDeficit - lower)
          assert.notEqual(normalized, 0n);
        if (checkLiteral && U <= 2 && [-1n, 1n, 3n].includes(delta)) {
          const part = Number(4n + delta);
          const L = U;
          const R = V;
          const literal = literalFourth(x, L, R, part) - literalFourth(y, L, R, part);
          const count = 4n * 3n ** BigInt(4 * (H + L + R + 1) + Number(delta) * x.length - 1);
          assert.equal(81n * literal * power(H + U + 1), delta * count * normalized);
          literalChecks++;
        }
        marginChecks++;
      }
    }
  }
  pairChecks++;
}

const spanLimit = Number(process.argv[2] ?? 15);
assert.ok(Number.isInteger(spanLimit) && spanLimit >= 3 && spanLimit <= 20);
for (let H = 3; H <= spanLimit; H++) {
  const buckets = new Map();
  for (let mask = 0; mask < (1 << (H - 1)); mask++) {
    const x = [0];
    for (let i = 1; i < H; i++) if (mask & (1 << (i - 1))) x.push(i);
    x.push(H);
    const reflected = reverse(x);
    const firstDifference = x.findIndex((u, i) => u !== reflected[i]);
    if (firstDifference !== -1 && x[firstDifference] > reflected[firstDifference]) continue;
    const key = x.length + '/' + scaledDistanceValue(x);
    const bucket = buckets.get(key) ?? [];
    for (const prior of bucket) {
      verifyPair(prior, x);
      verifyPair(prior, reflected);
    }
    bucket.push(x);
    buckets.set(key, bucket);
  }
}

const x = [0, 1, 4, 5, 6, 10, 11, 13];
const y = [0, 1, 2, 3, 4, 7, 10, 13];
verifyPair(x, y, true);
verifyPair(x, reverse(y), true);
for (const s of [3, 8]) {
  const X = [0, 1, 3 * s, 5 * s + 1, 6 * s, 7 * s, 7 * s + 1, 9 * s];
  const Y = [0, 1, 2 * s, 2 * s + 1, 3 * s, 6 * s, 7 * s + 1, 9 * s];
  verifyPair(X, Y, s === 3);
  verifyPair(X, reverse(Y), s === 3);
}

console.log({ spanLimit, pairChecks, homometric, convolutionChecks, marginChecks, literalChecks,
  residueChecks, rankChecks });
