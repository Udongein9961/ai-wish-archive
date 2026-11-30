import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import { admissibleRoots, evalAt } from './integer-polynomial-roots.mjs';

const maxSpan = 44;
const markCount = 8;
const z = Array.from({ length: 4 * maxSpan + 30 }, (_, i) => (-3n) ** BigInt(i));

function* templates(span, points = [0]) {
  if (points.length === markCount - 1) {
    yield [...points, span];
    return;
  }
  const limit = span - (markCount - points.length - 1);
  for (let next = points.at(-1) + 1; next <= limit; next++) {
    yield* templates(span, [...points, next]);
  }
}

const reflect = (points) => points.toReversed().map(point => points.at(-1) - point);

function signature(points, span) {
  let energy = 0n;
  let alternating = 0;
  for (let i = 0; i < points.length; i++) {
    if (i % 2 === 1) alternating += points[i] - points[i - 1];
    for (let j = i + 1; j < points.length; j++) {
      energy += z[span - points[j] + points[i]];
    }
  }
  return `${energy}:${alternating}`;
}

function distanceHistogram(points, span) {
  const histogram = Array(span + 1).fill(0);
  for (let i = 0; i < points.length; i++) for (let j = i + 1; j < points.length; j++) {
    histogram[points[j] - points[i]]++;
  }
  return histogram.join('');
}

const packed = (points, span) => points.slice(1, -1).reduce((key, point) => key * span + point, 0);
function unpack(key, span) {
  const points = Array.from({ length: markCount - 2 }, () => {
    const point = key % span;
    key = Math.floor(key / span);
    return point;
  });
  return [0, ...points.reverse(), span];
}

// The three coordinates give the intrinsic coefficients of d, d² and d³,
// with the moment difference in marked-margins.md multiplied by 16 z^(H+2).
function intrinsic(points, span) {
  let linear = 0n, quadratic = 0n, cubic = 0n;
  for (const a of points) for (const b of points) {
    const distance = Math.abs(a - b);
    linear -= 576n * BigInt(2 * distance + 1) * z[span - distance];
    for (const c of points) {
      quadratic -= 384n * z[span - Math.max(a, b, c) + Math.min(a, b, c)];
      for (const e of points) {
        const [l, m, n, r] = [a, b, c, e].sort((x, y) => x - y);
        cubic += 25n * z[span - (m - l + r - n)] + 16n * z[span - (r - l)];
      }
    }
  }
  return [linear, quadratic, cubic];
}

function boundary(points, span) {
  let constant = 0n, linear = 0n;
  for (const [i, point] of points.entries()) {
    constant -= 19n * z[span - point];
    linear += 6n * BigInt(2 * i + 1) * z[span - point];
  }
  return [constant, linear];
}

const diff = (a, b) => a.map((x, i) => x - b[i]);
function fourthPolynomial(internal, left, right, span, L, R) {
  const k = Math.max(span + 2, span + L + 1, span + R + 1);
  const coefficients = [0n, ...internal.map(x => x * z[k - span - 2])];
  for (const [margin, edge] of [[L, left], [R, right]]) {
    coefficients[0] += 16n * edge[0] * z[k - span - margin - 1];
    coefficients[1] += 16n * edge[1] * z[k - span - margin - 1];
  }
  return coefficients;
}

function confirmFourth(u, v, span, L, R, d, internal, left, right) {
  const polynomial = (points) => {
    const marks = new Set(points.map(point => point + L));
    return specialization(Array.from({ length: L + span + R + 1 }, (_, i) => marks.has(i) ? 4 + Number(d) : 4));
  };
  const order = 4 * (L + span + R + 1) + markCount * Number(d);
  const moment = p => p.reduce((sum, a, i) => sum + a * BigInt(2 * i - 3 * order) ** 4n, 0n);
  const expected = evalAt(fourthPolynomial(internal, left, right, span, L, R), d);
  const k = Math.max(span + 2, span + L + 1, span + R + 1);
  assert.equal(d * expected * 4n * 3n ** BigInt(order - 1), 9n * z[k] * (moment(polynomial(u)) - moment(polynomial(v))));
}

assert(Number.isSafeInteger(maxSpan ** (markCount - 2)));
let tested = 0, sameStatistics = 0, nonhomometric = 0, marginChecks = 0, directChecks = 0, intrinsicChecks = 0;
let sameCentralGap = 0, sameCentralGapHomometric = 0;
const ties = [];
for (let span = 7; span <= maxSpan; span++) {
  const seen = new Map();
  for (const x of templates(span)) {
    const xr = reflect(x);
    const different = x.findIndex((point, i) => point !== xr[i]);
    if (different >= 0 && x[different] > xr[different]) continue;
    tested++;
    const key = signature(x, span);
    const old = seen.get(key);
    const bucket = old === undefined ? [] : typeof old === 'number' ? [old] : old;
    for (const word of bucket) {
      const y = unpack(word, span);
      const homometric = distanceHistogram(x, span) === distanceHistogram(y, span);
      sameStatistics++;
      if (!homometric) nonhomometric++;
      if (x[4] - x[3] === y[4] - y[3]) {
        sameCentralGap++;
        if (homometric) sameCentralGapHomometric++;
      }
      const internal = diff(intrinsic(x, span), intrinsic(y, span));
      assert.deepEqual(admissibleRoots(internal), [], `Vanishing intrinsic term at span ${span}, ${x}, ${y}`);
      intrinsicChecks++;
      for (const u of [x, xr]) for (const v of [y, reflect(y)]) {
        const left = diff(boundary(u, span), boundary(v, span));
        const right = diff(boundary(reflect(u), span), boundary(reflect(v), span));
        if (span <= 20) {
          confirmFourth(u, v, span, 3, 1, -1n, internal, left, right);
          confirmFourth(u, v, span, 2, 2, 5n, internal, left, right);
          directChecks += 2;
        }
        for (let R = 0; R <= span + 10; R++) for (let L = R; L <= 2 * span + 7; L++) {
          if (homometric && L > R && L >= 2) continue;
          if (L >= span && L - R >= span - 2) continue;
          const p = fourthPolynomial(internal, left, right, span, L, R);
          for (const d of admissibleRoots(p)) ties.push({ span, u, v, L, R, d });
          marginChecks++;
        }
      }
    }
    const word = packed(x, span);
    if (old === undefined) seen.set(key, word);
    else {
      bucket.push(word);
      seen.set(key, bucket);
    }
  }
}

assert.equal(ties.length, 0);
console.log(JSON.stringify({ maxSpan, tested, sameStatistics, nonhomometric, sameCentralGap, sameCentralGapHomometric,
  marginChecks, directChecks, intrinsicChecks, ties },
  (_, x) => typeof x === 'bigint' ? x.toString() : x));
