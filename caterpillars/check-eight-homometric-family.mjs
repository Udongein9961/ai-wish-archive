import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import { statistics } from './coloring-weight-taylor.mjs';

const X = [[0, 0], [1, 0], [5, 0], [5, 1], [6, 1], [8, 1], [9, 1], [12, 1]];
const Y = [[0, 0], [1, 0], [3, 0], [4, 0], [7, 0], [7, 1], [8, 1], [12, 1]];
const plus = (left, right) => left.map((v, i) => v + right[i]);
const minus = (left, right) => left.map((v, i) => v - right[i]);

function accumulate(poly, exponent, coefficient) {
  const key = exponent.join(',');
  poly.set(key, (poly.get(key) ?? 0n) + coefficient);
}

function product(left, right) {
  const result = new Map();
  for (const [u, a] of left) for (const [v, b] of right) {
    accumulate(result, plus(u.split(',').map(Number), v.split(',').map(Number)), a * b);
  }
  return result;
}

const poly = (...terms) => new Map(terms.map(([s, t, coefficient]) => [`${s},${t}`, BigInt(coefficient)]));
const canonical = p => [...p].filter(([, coefficient]) => coefficient !== 0n).sort(([a], [b]) => a.localeCompare(b));
const difference = (left, right) => {
  const p = new Map(left);
  for (const [index, coefficient] of right) accumulate(p, index.split(',').map(Number), -coefficient);
  return p;
};

function shapes(points) {
  const three = new Map(), four = new Map(), pair = new Map(), constant = new Map(), slope = new Map();
  for (const [a, position] of points.entries()) {
    for (const exponent of [position, minus(points.at(-1), points.at(-1 - a))]) {
      accumulate(constant, exponent, -19n);
      accumulate(slope, exponent, 6n * BigInt(2 * a + 1));
    }
    for (let b = 0; b < points.length; b++) {
      if (a < b) accumulate(pair, minus(points[b], points[a]), 1n);
      for (let c = 0; c < points.length; c++) {
        accumulate(three, minus(points[Math.max(a, b, c)], points[Math.min(a, b, c)]), 1n);
        for (let d = 0; d < points.length; d++) {
          const [f, g, h, i] = [a, b, c, d].sort((u, v) => u - v).map(j => points[j]);
          accumulate(four, plus(minus(g, f), minus(i, h)), 25n);
          accumulate(four, minus(i, f), 16n);
        }
      }
    }
  }
  return { three, four, pair, constant, slope };
}

const sx = shapes(X), sy = shapes(Y);
const common = poly([3, 1, 1], [5, 1, -1]);
const claims = {
  pair: new Map(),
  three: product(common, poly([0, 0, 6], [4, 0, -6])),
  four: product(common, poly([0, 0, 360], [1, 0, -816], [2, 0, -1584], [3, 0, -816], [4, 0, -2712])),
  constant: product(poly([4, 0, 19], [6, 0, -19]), poly([0, 0, 1], [2, 1, -1])),
  slope: poly([3, 0, -12], [4, 0, -30], [6, 0, 42], [6, 1, 54], [8, 1, -66], [9, 1, 12]),
};
for (const [key, expected] of Object.entries(claims)) {
  assert.deepEqual(canonical(difference(sx[key], sy[key])), canonical(expected));
}

function valuation(n) {
  assert.notEqual(n, 0n);
  let result = 0;
  while (n % 3n === 0n) { n /= 3n; result++; }
  return result;
}

const power = exponent => (-3n) ** BigInt(exponent);
function signedParts(points, left, right, delta, scale) {
  const n = points.at(-1) + left + right + 1;
  const marks = new Set(points.map(point => point + left));
  const parts = Array.from({ length: n }, (_, i) => marks.has(i) ? 4 + delta : 4);
  const states = [];
  let signed = 0, unsigned = 0, odd = false;
  for (const part of parts) {
    states.push([signed, unsigned, BigInt(3 * part - 4), BigInt(2 * part)]);
    if (part % 2) odd = !odd;
    signed += odd ? -1 : 1;
    unsigned += odd ? 0 : 1;
  }
  let first = 0n, second = 0n;
  for (const [i, [u, v, b, a]] of states.entries()) {
    for (const [w, z, c, e] of states.slice(i + 1)) {
      first += b * c * power(scale - (w - u));
      second += a * e * power(scale - (z - v));
    }
  }
  return { parts, first, second, taylor: statistics(parts, -1n).taylor };
}

function collapsed(heights, increments, left, right, scale) {
  const span = heights.at(-1) + left + right;
  return increments.reduce((sum, value, i) => {
    const h = heights[i] + left, delta = BigInt(value);
    sum += 2n * delta * (power(scale - h) + power(scale - span + h));
    sum += delta * delta * power(scale) / 2n;
    for (let j = i + 1; j < heights.length; j++) {
      sum += delta * BigInt(increments[j]) * power(scale - heights[j] + heights[i]);
    }
    return sum;
  }, 0n);
}

function moments(parts) {
  const order = parts.reduce((sum, part) => sum + part, 0);
  return specialization(parts).reduce(([second, fourth], coefficient, i) => {
    const r = BigInt(2 * i - 3 * order) ** 2n;
    return [second + coefficient * r, fourth + coefficient * r * r];
  }, [0n, 0n]);
}

let comparisons = 0, collapsedChecks = 0, fourthChecks = 0;
for (const s of [1, 2, 3, 5]) for (const t of [1, s + 1]) for (const d of [-1, 1, 3, 9, 81]) {
  // Large d is included only at the scale needed for a diagonal valuation.
  if (d === 81 && s !== 5) continue;
  const positions = X.map(([a, b]) => a * s + b * t);
  const other = Y.map(([a, b]) => a * s + b * t);
  const span = positions.at(-1);
  const gaps = points => points.slice(1).map((point, i) => point - points[i]);
  const oddGapSum = points => gaps(points).reduce((sum, gap, i) => sum + (i % 2 ? 0 : gap), 0);
  assert.equal(oddGapSum(positions), 6 * s + t);
  assert.equal(oddGapSum(other), 6 * s + t);
  for (const [left, right] of [[0, 0], [1, 1], [3, 3], [0, 1], [2, 0]]) {
    for (const [reversed, compareTo] of [[false, other], [true, other.toReversed().map(i => span - i)]]) {
      const scale = span + left + right;
      const a = signedParts(positions, left, right, d, scale);
      const b = signedParts(compareTo, left, right, d, scale);
      assert.deepEqual(a.taylor.slice(0, 2), b.taylor.slice(0, 2));
      const signedDifference = a.first + a.second - b.first - b.second;
      assert.equal(4n * (a.taylor[2] - b.taylor[2]) * power(scale), a.taylor[0] * signedDifference);
      const diagonal = s === valuation(BigInt(d)) + 1 && s >= 2;
      if (!reversed && left === right) {
        const innerA = collapsed([0, 4 * s, 5 * s, 6 * s], [8*s+4*d, 8*t+4*d, 16*s+4*d, 24*s+4*d], left, right, scale);
        const innerB = collapsed([0, 2 * s, 5 * s, 6 * s], [8*s+4*d, 8*s+4*d, 8*t+4*d, 32*s+4*d], left, right, scale);
        assert.equal(a.second - b.second, innerA - innerB);
        if (left > 0) assert.equal(valuation(signedDifference) - scale, valuation(BigInt(s)) - 6 * s - left);
        if (left === 0 && diagonal) assert.equal(valuation(signedDifference) - scale,
          valuation(BigInt(s) * BigInt(4 * s + 2 * d + 1)) - 6 * s);
        collapsedChecks++;
      }
      if (left !== right || (left === 0 && !diagonal)) {
        if (d <= 9 && t === 1) {
          const [varianceA, fourthA] = moments(a.parts), [varianceB, fourthB] = moments(b.parts);
          assert.equal(varianceA, varianceB);
          assert.notEqual(fourthA, fourthB);
          fourthChecks++;
        }
      } else assert.notEqual(a.taylor[2], b.taylor[2]);
      comparisons++;
    }
  }
}
console.log({ symbolicIdentities: Object.keys(claims).length, comparisons, collapsedChecks, fourthChecks });
