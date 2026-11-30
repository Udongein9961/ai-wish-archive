import assert from 'node:assert/strict';
import { add, multiplyByColors, specialization } from './coloring-polynomial.mjs';

const colors = [0, 1, 2, 3];
const leafColors = colors.map(c => colors.filter(d => d !== c));
const f = [-3n, -1n, 1n, 3n];
const g = [1n, -1n, -1n, 1n];
const powers = Array.from({ length: 14 }, (_, i) => (-3n) ** BigInt(i));

function* colorings(length, word = []) {
  if (word.length === length) {
    yield word;
    return;
  }
  for (const color of colors) {
    if (word.at(-1) !== color) yield* colorings(length, [...word, color]);
  }
}

function coreProfiles(length, markWeights, b, D) {
  const profiles = new Map();
  for (const word of colorings(length)) {
    const histogram = [0, 0, 0, 0];
    const spineWeight = word.reduce((sum, c) => sum + c, 0);
    let polynomial = multiplyByColors([1n], [spineWeight]);
    for (const [i, c] of word.entries()) {
      if (markWeights.has(i)) histogram[c] += markWeights.get(i);
      else for (let j = 0; j < b; j++) polynomial = multiplyByColors(polynomial, leafColors[c]);
    }
    const key = histogram.join(',');
    profiles.set(key, add(profiles.get(key) ?? Array(D + 1).fill(0n), polynomial));
  }
  return profiles;
}

function* histograms(t) {
  for (let a = 0; a <= t; a++) {
    for (let b = 0; b <= t - a; b++) {
      for (let c = 0; c <= t - a - b; c++) yield [a, b, c, t-a-b-c];
    }
  }
}

const prime = 1000003;
for (let divisor = 2; divisor * divisor <= prime; divisor++) assert.notEqual(prime % divisor, 0);
assert(Number.isSafeInteger(prime ** 2));
function powMod(base, exponent) {
  let result = 1;
  for (; exponent > 0; exponent = Math.floor(exponent / 2)) {
    if (exponent % 2 === 1) result = result * base % prime;
    base = base * base % prime;
  }
  return result;
}

function recoverProfiles(polynomial, degreeBound, values, e, n) {
  const block = degreeBound + 1;
  const width = values.length * block;
  const rhs = polynomial.map(value => Number(value % BigInt(prime)));
  const pivots = Array(width).fill(null);
  let rank = 0;
  for (let q = 0; q <= 3 * polynomial.length && rank < width; q++) {
    const qPowers = [1, q, q*q % prime, q*q % prime*q % prime];
    const qTotal = qPowers.reduce((sum, term) => sum + term);
    const leaf = qPowers.map(value => powMod((qTotal - value) % prime, e));
    const row = new Float64Array(width + 1);
    for (const [j, counts] of values.entries()) {
      let value = counts.reduce((product, count, c) => product * powMod(leaf[c], count) % prime, 1);
      for (let k = 0; k < block; k++) {
        row[j*block+k] = value;
        value = value * q % prime;
      }
    }
    row[width] = rhs.reduceRight((value, c) => (value * q + c) % prime, 0);
    for (let j = 0; j <= width; j++) {
      if (row[j] === 0) continue;
      assert(j < width);
      if (!pivots[j]) {
        const inverse = powMod(row[j], prime - 2);
        for (let k = j; k <= width; k++) row[k] = row[k] * inverse % prime;
        pivots[j] = row;
        rank++;
        break;
      }
      const multiple = row[j];
      for (let k = j; k <= width; k++) {
        row[k] -= multiple * pivots[j][k] % prime;
        if (row[k] < 0) row[k] += prime;
      }
    }
  }
  assert.equal(rank, width);
  assert(4n * 3n ** BigInt(n - 1) < BigInt(prime));
  const coefficients = Array(width);
  for (let j = width - 1; j >= 0; j--) {
    let r = pivots[j][width];
    for (let k = j + 1; k < width; k++) {
      r -= pivots[j][k] * coefficients[k] % prime;
      if (r < 0) r += prime;
    }
    coefficients[j] = r;
  }
  return new Map(values.map((counts, j) => [counts.join(','),
    coefficients.slice(j*block, (j+1)*block).map(BigInt)]));
}

function moments(profiles, length, b, countAll = x => x, countSelected = countAll) {
  const result = { count: 0n, cross: 0n, third: 0n, markedSquare: 0n };
  const order = (b+1) * length;
  for (const [key, original] of profiles) {
    const histogram = key.split(',').map(Number);
    const Z = histogram.reduce((value, k, c) => value + BigInt(countSelected(k)) * f[c], 0n);
    const W = histogram.reduce((value, k, c) => value + BigInt(countSelected(k)) * g[c], 0n);
    let polynomial = original;
    for (const c of colors) {
      for (let j = 0; j < b * countAll(histogram[c]); j++) {
        polynomial = multiplyByColors(polynomial, leafColors[c]);
      }
    }
    for (const [i, coefficient] of polynomial.entries()) {
      const Y = BigInt(2*i - 3*order);
      result.count += coefficient;
      result.cross += coefficient * Y * Z;
      result.third += coefficient * Y * Y * W;
      result.markedSquare += coefficient * Z * Z;
    }
  }
  return result;
}

function energy(marks, length) {
  let sum = 0n;
  for (const [i, a] of marks.entries()) {
    for (const c of marks.slice(i+1)) sum += powers[length-1-c+a];
  }
  return sum;
}

function reconstruct(data, length, t, b) {
  const scaled = b === 3 ? -3n * powers[length-1] * data.third
    : 3n * powers[length-1] * data.cross;
  const denominator = data.count * (b === 3 ? 16n : 5n * BigInt(3-b));
  assert.equal(scaled % denominator, 0n);
  const mixed = scaled / denominator;
  const base = -3n;
  let code = BigInt(t) * (powers[length] + powers[length-1]) - (base-1n) * mixed;
  const mirror = Array(length);
  for (let i = length-1; i >= 0; i--) {
    mirror[i] = Number((code % 3n + 3n) % 3n);
    code = (code - BigInt(mirror[i])) / base;
  }
  assert.equal(code, 0n);
  const twiceEnergy = powers[length-1] * (data.markedSquare - 5n * BigInt(t) * data.count);
  const divisor = 10n * data.count;
  assert.equal(twiceEnergy % divisor, 0n);
  const expected = twiceEnergy / divisor;
  const words = new Set();
  for (let mask = 0; mask < 2 ** length; mask++) {
    const list = Array.from({ length }, (_, i) => i).filter(i => (mask & (1 << i)) !== 0);
    if (list.length !== t || energy(list, length) !== expected) continue;
    if (!mirror.every((v, i) => v === Number(list.includes(i)) + Number(list.includes(length-1-i)))) continue;
    words.add(canonical(list, length));
  }
  assert.equal(words.size, 1);
  return [...words][0];
}

function canonical(marks, length) {
  return [marks.join(','), marks.toReversed().map(i => length-1-i).join(',')].sort()[0];
}

function exactOrder(polynomial) {
  let order = 1;
  let total = polynomial.reduce((sum, c) => sum + c, 0n) / 4n;
  while (total > 1n) {
    assert.equal(total % 3n, 0n);
    total /= 3n;
    order++;
  }
  return order;
}

function verifyCoefficients(recovered, expected) {
  for (const [key, row] of recovered) {
    assert.deepEqual(row, expected.get(key) ?? Array(row.length).fill(0n));
  }
}

let momentChecks = 0;
for (const b of [0, 1, 2, 3, 5]) {
  for (let length = 2; length <= 5; length++) {
    for (let mask = 1; mask < 2 ** length; mask++) {
      const marks = Array.from({ length }, (_, i) => i).filter(i => (mask & (1 << i)) !== 0);
      if (b === 0 && (!marks.includes(0) || !marks.includes(length-1))) continue;
      const n = length + b * (length - marks.length);
      const weights = new Map(marks.map(i => [i, 1]));
      const data = moments(coreProfiles(length, weights, b, 3*n), length, b);
      assert.equal(reconstruct(data, length, marks.length, b), canonical(marks, length));
      momentChecks++;
    }
  }
}

const demonstrations = [];
for (const { length, marks, b } of [
  { length: 4, marks: [1, 3], b: 3 },
  { length: 5, marks: [1, 2], b: 1 },
]) {
  const t = marks.length;
  const n = length + b * (length-t);
  const u = (t+2)*(t+1)/2;
  const e = Math.floor(u*n + 5*u*(u-1)/6 + u-1) + 1;
  const polynomial = specialization(Array.from({ length }, (_, i) => 1 + (marks.includes(i) ? e : b)));
  const order = exactOrder(polynomial);
  const recoveredT = Math.floor(order/e);
  const recoveredN = order % e;
  const recoveredLength = (recoveredN + b * recoveredT)/(b+1);
  const recovered = recoverProfiles(polynomial, 3*recoveredN, [...histograms(recoveredT)], e, recoveredN);
  const expected = coreProfiles(length, new Map(marks.map(i => [i, 1])), b, 3*n);
  verifyCoefficients(recovered, expected);
  const pattern = reconstruct(moments(recovered, recoveredLength, b), recoveredLength, recoveredT, b);
  assert.equal(pattern, canonical(marks, length));
  demonstrations.push({ order, baseLeaves: b, markedLeaves: e, pattern });
}

const multilevel = (() => {
  const length = 5;
  const b = 1;
  const M = 3;
  const E = 141;
  const weights = new Map([[0, 1], [3, M]]);
  const polynomial = specialization(Array.from({ length }, (_, i) =>
    1 + (weights.has(i) ? E * weights.get(i) : b)));
  const order = exactOrder(polynomial);
  const n = order % E;
  const typeCode = Math.floor(order / E);
  const first = x => x % M;
  const second = x => Math.floor(x / M);
  const both = x => first(x) + second(x);
  const lengthRead = (n + b * both(typeCode)) / (b+1);
  const values = [...histograms(first(typeCode))].flatMap(a =>
    [...histograms(second(typeCode))].map(d => a.map((count, c) => count + M*d[c])));
  const recovered = recoverProfiles(polynomial, 3*n, values, E, n);
  verifyCoefficients(recovered, coreProfiles(length, weights, b, 3*n));
  const [a, d, union] = [first, second, both].map(read =>
    reconstruct(moments(recovered, lengthRead, b, both, read), lengthRead, read(typeCode), b));
  const left = Number(a);
  const possible = [Number(d), lengthRead-1-Number(d)].filter(right =>
    left !== right && canonical([left, right].sort((x,y) => x-y), lengthRead) === union);
  assert.deepEqual([left, ...possible], [...weights.keys()]);
  return { order, baseLeaves: b, markedLeaves: [E, M*E], positions: [left, ...possible] };
})();

console.log({ momentChecks, demonstrations, multilevel });
