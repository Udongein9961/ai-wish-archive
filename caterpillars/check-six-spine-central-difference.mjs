import assert from "node:assert/strict";
import { specialization, spineTwoColors } from "./coloring-polynomial.mjs";

const colors = [1, 2, 3];
const words = [];
function visit(word) {
  if (word.length === 6) words.push({ word, degree: word.reduce((a, b) => a + b) });
  else for (const c of colors) if (c !== word.at(-1)) visit([...word, c]);
}
visit([]);
const groups = Array.from({ length: 7 }, (_, i) => words.filter(({ degree }) => degree === i + 9));
assert.deepEqual(groups.map(group => group.length), [2, 10, 20, 32, 20, 10, 2]);
const positions = [0, 1, 2, 3, 4, 5];
const countAvoiding = (group, color) => positions.map(i => group.filter(({ word }) => word[i] !== color).length);
assert.deepEqual(countAvoiding(groups[1], 1), [3, 7, 5, 5, 7, 3]);
assert.deepEqual(countAvoiding(groups[1], 2), [8, 5, 7, 7, 5, 8]);
assert.deepEqual(countAvoiding(groups[2], 1), [11, 12, 12, 12, 12, 11]);
assert.deepEqual(positions.map(i => positions.map(j =>
  groups[2].filter(({ word }) => word[i] !== 1 && word[j] !== 1).length)), [
  [11, 3, 9, 5, 7, 6], [3, 12, 4, 9, 6, 7], [9, 4, 12, 4, 9, 5],
  [5, 9, 4, 12, 4, 9], [7, 6, 9, 4, 12, 3], [6, 7, 5, 9, 3, 11],
]);

function binomial(n, k) {
  let value = 1n;
  for (let j = 1n; j <= k; j++) value = value * (n - j + 1n) / j;
  return value;
}

const nonconstant = [[0n, 0n, 1n, 1n], [0n, 1n, 0n, 1n], [0n, 1n, 1n, 0n]];
function multiply(a, b, precision) {
  return Array.from({ length: precision + 1 }, (_, i) =>
    a.slice(0, i + 1).reduce((sum, value, j) => sum + value * (b[i - j] ?? 0n), 0n));
}

function factor(c, n, precision) {
  const result = [1n, ...Array(precision).fill(0n)];
  let power = [1n];
  for (let k = 1; k <= precision; k++) {
    power = multiply(power, nonconstant[c - 1], precision);
    const coefficient = binomial(n, BigInt(k));
    for (let i = 0; i <= precision; i++) result[i] += coefficient * power[i];
  }
  return result;
}

function coefficient(leaves, target) {
  let result = 0n;
  for (const { word, degree } of words) {
    const precision = target - degree;
    if (precision < 0) continue;
    const counts = [0n, 0n, 0n];
    for (const i of positions) counts[word[i] - 1] += leaves[i];
    const product = colors.reduce((acc, c) => multiply(acc,
      factor(c, counts[c - 1], precision), precision), [1n]);
    result += product[precision];
  }
  return result;
}

function leavesAt([s1, s2, s3], u, z, x) {
  const y = x - u;
  const doubled = [s1 + x, s2 + y, s3 + z, s3 - z, s2 - y, s1 - x];
  assert(doubled.every(value => value % 2n === 0n));
  return doubled.map(value => value / 2n);
}

function variance(leaves) {
  const x = leaves.map(e => e - 3n);
  return x.reduce((total, first, i) => total + x.reduce((row, second, j) =>
    row - (-3n) ** BigInt(5 - Math.abs(i - j)) * first * second, 0n), 0n);
}

function independentChecks() {
  let count = 0;
  for (const w of [-4n, -2n, 0n, 2n, 4n]) {
    let common = null;
    let commonVariance = null;
    const sums = [68n + w, 60n + 2n * w, 42n - w];
    for (const z of [-2n, 0n, 2n]) {
      for (const x of [-2n, 0n, 2n]) {
        const u = w - z;
        const y = x - u;
        const leaves = leavesAt(sums, u, z, x);
        const polynomial = specialization(leaves.map(e => Number(e + 1n)));
        const T = sums.reduce((a, b) => a + b);
        const A = (T + w) / 2n;
        const B = (T - w) / 2n;
        const k = 2n * sums[1] + sums[2];
        assert.equal(polynomial[11], binomial(A, 2n) + binomial(B, 2n) + 4n * T + 2n * k + 20n);
        const twelfth = 2n * (binomial(A, 3n) + binomial(B, 3n) + 2n * A * B + 21n * T +
          3n * binomial(A, 2n) + 3n * binomial(B, 2n) + 32n) + k * k - 2n * k + z * z - 4n * sums[1];
        assert.equal(2n * polynomial[12], twelfth);
        const q13 = 5n * x * x + 6n * y * y + (k + 4n) * z * z - 8n * x * y + 8n * x * z - 8n * y * z;
        const v = 122n * x * x + 126n * y * y + 162n * z * z - 84n * x * y + 36n * x * z - 108n * y * z;
        common ??= 4n * polynomial[13] - q13;
        commonVariance ??= variance(leaves) - v;
        assert.equal(4n * polynomial[13] - q13, common);
        assert.equal(variance(leaves) - v, commonVariance);
        for (const target of [11, 12, 13, 14, 15]) assert.equal(coefficient(leaves, target), polynomial[target]);
        count++;
      }
    }
  }
  return count;
}

function* simplex(base, remaining, next = 0) {
  if (next === base.length) {
    yield base;
    return;
  }
  for (let shift = 0; shift <= remaining; shift++) {
    yield* simplex(base.with(next, base[next] + 2n * BigInt(shift)), remaining - shift, next + 1);
  }
}

function change(sums, k, x, target) {
  const next = 36n * k - x;
  const first = leavesAt(sums, 27n * k, 19n * k, x);
  const second = leavesAt(sums, 27n * k, 19n * k, next);
  return coefficient(second, target) - coefficient(first, target);
}

let linearChecks = 0;
for (const [s1, s2, s3, k, x] of simplex([0n, 0n, 0n, 2n, 0n], 1)) {
  const r = 36n * k - 2n * x;
  const difference = change([s1, s2, s3], k, x, 14);
  assert.notEqual(k * r, 0n);
  assert.equal(4n * difference, k * r * (-75n * s1 + 56n * s2 - 179n));
  linearChecks++;
}

let quadraticChecks = 0;
for (const [j, s3, k, x] of simplex([0n, 1n, 1n, 1n], 2)) {
  const next = 36n * k - x;
  const r = next - x;
  const difference = change([23n + 56n * j, 34n + 75n * j, s3], k, x, 15);
  const quotient = 118104n * j * j + 125856n * j + 30619n + 7452n * k * k + 19n * x * next;
  assert.notEqual(k * r, 0n);
  assert.equal(48n * difference, k * r * quotient);
  quadraticChecks++;
}

console.log(`${linearChecks} affine and ${quadraticChecks} quadratic interpolation points verified exactly.`);
console.log(`${independentChecks()} positive transfer formulas independently verified against the full ordinary P4.`);

const cubePowers = [[1n, 0n], [0n, 1n], [-1n, -1n]];
const centralMinimumChecks = [0, 0, 0, 0];
for (let m = 9; m <= 20; m++) {
  for (const leftDelay of [0, 2]) {
    for (const rightDelay of [0, 1]) {
      const a = m + (leftDelay ? 7 : 5);
      const b = m + 4;
      const d = m + 8;
      const f = m + 9;
      const e = m + 10 + Array.from({ length: 6 }, (_, i) => i).find(i =>
        ((m + 10 + i - d - f + 60) % 6 === 5) === (rightDelay === 1));
      const leaves = [a, b, m, d, e, f];
      const full = specialization(leaves.map(count => count + 1));
      const alternating = spineTwoColors(6, a + m + e, b + d + f);
      const expected = m + leftDelay + rightDelay;
      for (let degree = 0; degree <= expected; degree++) {
        const result = [0n, 0n];
        for (let n = degree; n < full.length; n++) {
          const delta = (full[n] - (alternating[n] ?? 0n)) * binomial(BigInt(n), BigInt(degree));
          const phase = cubePowers[(n - degree) % 3];
          result[0] += delta * phase[0];
          result[1] += delta * phase[1];
        }
        if (degree < expected) assert.deepEqual(result, [0n, 0n]);
        else assert.notDeepEqual(result, [0n, 0n]);
      }
      centralMinimumChecks[leftDelay + rightDelay]++;
    }
  }
}
console.log(`Exact Taylor expansions by central-minimum delay: ${centralMinimumChecks.join(", ")}.`);
