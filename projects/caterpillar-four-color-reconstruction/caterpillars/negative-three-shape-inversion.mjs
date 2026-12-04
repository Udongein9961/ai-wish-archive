import assert from 'node:assert/strict';
import { pathToFileURL } from 'node:url';

const digit = (x) => (x % 3n + 3n) % 3n;
const power = (exponent) => (-3n) ** BigInt(exponent);

// Multiply the distance multiset's evaluation at −1/3 by (−3)^H.
export function scaledDistanceValue(points) {
  const H = points.at(-1) - points[0];
  let sum = 0n;
  for (let i = 0; i < points.length; i++) for (let j = i + 1; j < points.length; j++) {
    sum += power(H - (points[j] - points[i]));
  }
  return sum;
}

export function invertDistanceValue(H, count, value) {
  assert(Number.isSafeInteger(H) && H >= 1);
  assert(Number.isSafeInteger(count) && count >= 2 && count <= H + 1);
  if (digit(value) !== 1n) return [];
  let states = [{ C: 2n, O: 0n, residual: (4n * value - 4n) / -3n, points: [0, H] }];
  let Z = -3n;
  for (let i = 1; i <= Math.floor(H / 2) && states.length > 0; i++) {
    const next = [];
    for (const { C, O, residual, points } of states) {
      const c = digit(residual);
      if (2 * i === H && c === 1n) continue;
      // The first asymmetric pair may always be oriented to the left.
      const signs = c !== 1n ? [0n] : O === 0n ? [1n] : [1n, -1n];
      for (const o of signs) {
        const added = c === 0n ? [] : c === 2n ? (2 * i === H ? [i] : [i, H - i]) : [o === 1n ? i : H - i];
        const newPoints = [...points, ...added];
        if (newPoints.length > count) continue;
        const numerator = residual - 2n * c * C + 2n * o * O - (c * c - o * o) * Z;
        assert.equal(numerator % 3n, 0n);
        next.push({ C: C + c * Z, O: O + o * Z, residual: numerator / -3n, points: newPoints });
      }
    }
    states = next;
    Z *= -3n;
  }
  return states.filter(({ points }) => points.length === count)
    .map(({ points }) => points.toSorted((a, b) => a - b))
    .filter(points => scaledDistanceValue(points) === value);
}

// Decode the root in the residue class 2 using digit-by-digit lifting.
export function rootDigits(input, upto) {
  const result = [2];
  let C = 2n, residual = (input - 4n) / -3n, Z = -3n;
  assert.equal(digit(input), 1n);
  for (let i = 1; i <= upto; i++) {
    const c = digit(residual);
    result.push(Number(c));
    residual = (residual - 2n * c * C - c * c * Z) / -3n;
    C += c * Z;
    Z *= -3n;
  }
  return result;
}

export function mirrorPrefix(H, value) {
  const root = rootDigits(4n * value, Math.floor(H / 2));
  const firstAsymmetric = root.indexOf(1);
  if (firstAsymmetric === -1) return { firstAsymmetric: null, pairedCounts: root };
  // A root digit at the midpoint cannot be asymmetric. For even H the actual
  // midpoint count is 0 or 2, so this case lies outside the valid-input domain.
  assert(2 * firstAsymmetric < H);
  const upto = Math.min(2 * firstAsymmetric, Math.floor(H / 2));
  const pairedCounts = rootDigits(4n * value + power(2 * firstAsymmetric), upto);
  return { firstAsymmetric, pairedCounts };
}

function* templates(H, count, prefix = [0]) {
  if (prefix.length === count - 1) { yield [...prefix, H]; return; }
  const max = H - (count - prefix.length - 1);
  for (let i = prefix.at(-1) + 1; i <= max; i++) yield* templates(H, count, [...prefix, i]);
}

function canonical(points) {
  const H = points.at(-1), set = new Set(points);
  for (let i = 1; 2 * i < H; i++) {
    if (set.has(i) !== set.has(H - i)) {
      return set.has(i) ? points : points.toReversed().map(point => H - point);
    }
  }
  return points;
}

function pairCounts(points) {
  const H = points.at(-1), set = new Set(points);
  return Array.from({ length: Math.floor(H / 2) + 1 }, (_, i) => Number(set.has(i)) + Number(set.has(H - i)));
}

function orientations(points) {
  const H = points.at(-1), set = new Set(points);
  return Array.from({ length: Math.floor(H / 2) + 1 }, (_, i) => Number(set.has(i)) - Number(set.has(H - i)));
}

function runChecks() {
  let representatives = 0, slots = 0, tiedSlots = 0, exposedPrefixes = 0, collisionChecks = 0;
  for (let H = 1; H <= 13; H++) for (let count = 2; count <= H + 1; count++) {
    const seen = new Map();
    for (const points of templates(H, count)) {
      if (canonical(points) !== points) continue;
      const value = scaledDistanceValue(points);
      if (!seen.has(value)) seen.set(value, []);
      seen.get(value).push(points.join(','));
      representatives++;
      const { firstAsymmetric, pairedCounts } = mirrorPrefix(H, value);
      const actual = pairCounts(points);
      assert.equal(firstAsymmetric, actual.includes(1) ? actual.indexOf(1) : null);
      assert.deepEqual(pairedCounts, actual.slice(0, pairedCounts.length));
      exposedPrefixes++;
    }
    for (const [value, expected] of seen) {
      const calculated = invertDistanceValue(H, count, value).map(points => points.join(','));
      assert.deepEqual(calculated.sort(), expected.sort());
      if (expected.length > 1) {
        const words = expected.map(pattern => pattern.split(',').map(Number));
        const profiles = words.map(pairCounts), signs = words.map(orientations);
        for (let i = 0; i < words.length; i++) for (let j = i + 1; j < words.length; j++) {
          const first = profiles[i].indexOf(1);
          assert(first > 0);
          assert.equal(profiles[j].indexOf(1), first);
          const flip = signs[i].findIndex((value, k) => value !== signs[j][k]);
          assert(flip > first);
          assert.equal(signs[i][flip] * signs[j][flip], -1);
          assert.equal(profiles[i].findIndex((value, k) => value !== profiles[j][k]), first + flip);
          assert(first + flip < Math.floor(H / 2));
          collisionChecks++;
        }
        tiedSlots++;
      }
      slots++;
    }
  }
  for (const points of [
    [0, 4, 35, 44, 56, 66, 96, 100],
    [0, 6, 801, 839, 1199, 1351, 2394, 2400],
    [0, 6, 70, 109, 231, 244, 366, 372],
  ]) {
    const H = points.at(-1);
    assert.deepEqual(invertDistanceValue(H, points.length, scaledDistanceValue(points)), [canonical(points)]);
  }
  console.log({ representatives, slots, tiedSlots, exposedPrefixes, collisionChecks, longExamples: 3 });
}

if (process.argv[1] && pathToFileURL(process.argv[1]).href === import.meta.url) runChecks();
