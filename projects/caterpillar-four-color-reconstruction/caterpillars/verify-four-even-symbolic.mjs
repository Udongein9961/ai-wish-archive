import assert from 'node:assert/strict';

function statistics(parts, weights) {
  let sum = 0, T = 0n, L = 0n, cubic = 0n, shiftedDifference = 0n;
  for (let i = 0; i < parts.length; i++) {
    const a = BigInt(parts[i]);
    sum += parts[i];
    T += a * a * weights[0];
    cubic += a ** 3n * weights[0];
    shiftedDifference += (3n * a * a + 3n * a + 1n) * weights[0];
    let interval = a;
    for (let j = i + 1; j < parts.length; j++) {
      const b = BigInt(parts[j]), d = BigInt(j - i), weight = weights[j - i];
      interval += b;
      T += 2n * a * b * weight;
      L += (a + b) * weight;
      // The ordered triples with minimum i and maximum j have total weight
      // 3*a*b*(2*interval-a-b). Shifting all parts by 1 adds 2*d to the bracket.
      const bracket = 2n * interval - a - b;
      const term = a * b * bracket;
      cubic += 3n * term * weight;
      shiftedDifference += 3n * ((a + 1n) * (b + 1n) * (bracket + 2n * d) - term) * weight;
    }
  }
  return { sum, T, L, cubic, shiftedDifference };
}

function canonical(parts) {
  for (let i = 0, j = parts.length - 1; i < j; i++, j--) {
    if (parts[i] !== parts[j]) return parts[i] < parts[j];
  }
  return true;
}

function mirrorSums(parts) {
  return parts.map((x, i) => x + parts[parts.length - 1 - i]);
}

const maximumLength = 9;
let representatives = 0, tiedPairs = 0, sameSignPairs = 0, singleNonzeroPairs = 0;
const oppositeSignPairs = [];
for (let length = 1; length <= maximumLength; length++) {
  const weights = Array.from({ length }, (_, d) => (-1n) ** BigInt(d) * 3n ** BigInt(length - 1 - d));
  const seen = new Map();
  let count = 0;
  for (let word = 0; word < 4 ** length; word++) {
    const parts = Array.from({ length }, (_, i) => (word >>> (2 * i)) & 3);
    if (!canonical(parts)) continue;
    count++;
    const stat = statistics(parts, weights);
    const key = [stat.sum, stat.T, stat.L].join(',');
    let bucket = seen.get(key);
    if (!bucket) {
      bucket = [];
      seen.set(key, bucket);
    }
    for (const [other, prev] of bucket) {
      assert.deepEqual(mirrorSums(parts), mirrorSums(other));
      const A = stat.shiftedDifference - prev.shiftedDifference;
      const B = stat.cubic - prev.cubic;
      assert(A !== 0n || B !== 0n);
      tiedPairs++;
      if (A * B > 0n) {
        sameSignPairs++;
      } else if (A === 0n || B === 0n) {
        singleNonzeroPairs++;
      } else {
        // The only root with positive (a-1),h is h/(a-1) = 2/3.
        assert.equal(3n * A, -2n * B);
        oppositeSignPairs.push({ length, parts, other, A: A.toString(), B: B.toString() });
      }
    }
    bucket.push([parts, stat]);
  }
  assert.equal(count, (4 ** length + 4 ** Math.ceil(length / 2)) / 2);
  representatives += count;
}

const boundaryA = [0, 2, 3, 1, 1, 0, 1, 0, 3, 3];
const boundaryB = [0, 2, 0, 0, 1, 0, 2, 3, 3, 3];
const boundaryWeights = Array.from({ length: 10 }, (_, d) => (-1n) ** BigInt(d) * 3n ** BigInt(9 - d));
const a = statistics(boundaryA, boundaryWeights), b = statistics(boundaryB, boundaryWeights);
assert.deepEqual([a.sum, a.T, a.L], [b.sum, b.T, b.L]);
assert.deepEqual(mirrorSums(boundaryA), mirrorSums(boundaryB));
assert.equal(a.shiftedDifference - b.shiftedDifference, 41472n);
assert.equal(a.cubic - b.cubic, -15552n);

// Arithmetic in Z[zeta] with zeta^2 + zeta + 1 = 0.
const powersOfZeta = [[1, 0], [0, 1], [-1, -1]];
const plus = ([u, v], [s, t]) => [u + s, v + t];
const times = ([u, v], [s, t]) => [u * s - v * t, u * t + v * s - v * t];

function alternatingFactor(parts, stepModThree) {
  if (parts.length === 0) return [1, 0];
  const products = [[1, 0], [1, 0]];
  for (let i = 0; i < parts.length; i++) {
    const ratio = powersOfZeta[(2 + stepModThree * parts[i]) % 3].map((x) => -x);
    products[i % 2] = times(products[i % 2], ratio);
  }
  return plus(...products);
}

function defectCoefficient(parts, stepModThree) {
  let result = [0, 0];
  for (let i = 0; i < parts.length; i++) {
    if (parts[i] !== 0) continue;
    result = plus(result, times(alternatingFactor(parts.slice(0, i), stepModThree),
      alternatingFactor(parts.slice(i + 1), stepModThree)));
  }
  return result;
}

const cyclotomicDifferences = [2, 1, 0].map((stepModThree) => {
  const first = defectCoefficient(boundaryA, stepModThree);
  const second = defectCoefficient(boundaryB, stepModThree);
  return first.map((x, i) => x - second[i]);
});
assert.deepEqual(cyclotomicDifferences, [[-3, 3], [-2, -1], [2, 4]]);

console.log(JSON.stringify({ maximumLength, representatives, tiedPairs, sameSignPairs,
  singleNonzeroPairs, oppositeSignPairs, cyclotomicDifferences }));
