import assert from "node:assert/strict";
import { specialization } from "./coloring-polynomial.mjs";

function pair(m, c, z, k, sign) {
  const B = z + 10;
  const y = sign * z;
  const next = sign * (z - 2 * k);
  return [[3, (B + y) / 2, c, (B - y) / 2, m + 3],
    [3, (B + next) / 2, c + 1, (B - next) / 2, m + 2]];
}

function variance(leaves) {
  const heights = leaves.map(count => BigInt(count - 3));
  return heights.reduce((total, a, i) => total + heights.reduce((row, b, j) =>
    row + (-3n) ** BigInt(4 - Math.abs(i - j)) * a * b, 0n), 0n);
}

function verifyLow(m, c, z, k, sign) {
  const s = z - k;
  const [first, second] = pair(m, c, z, k, sign);
  const firstPolynomial = specialization(first.map(e => e + 1));
  const secondPolynomial = specialization(second.map(e => e + 1));
  const changes = Number(k === 1) + Number(s === 1) + 2 * Number(m === 3) - 4 * Number(c === 5);
  const eleventh = 3 * c - 2 * m - 7 - (1 + sign) * z - 2 * k * s - 2 * sign * (m - 2) * k + changes;
  const eighthVariance = 18 * c - 18 * m - 48 - 3 * (1 + sign) * z - 18 * k * s - 6 * sign * (m - 1) * k;
  assert.equal(secondPolynomial[11] - firstPolynomial[11], BigInt(eleventh));
  assert.equal(variance(second) - variance(first), 8n * BigInt(eighthVariance));
  return [firstPolynomial, secondPolynomial];
}

let formulas = 0;
for (const sign of [-1, 1]) {
  for (let m = 3; m <= 8; m++) {
    for (let c = 5; c <= 10; c++) {
      for (let z = 2; z <= 7; z++) {
        for (let k = 1; k < z; k++) {
          verifyLow(m, c, z, k, sign);
          formulas++;
        }
      }
    }
  }
}

const zero = [0n, 0n];
const omega = [0n, 1n];
const scale = [1n, -1n];
const add = ([a, b], [c, d]) => [a + c, b + d];
const times = ([a, b], [c, d]) => [a * c - b * d, a * d + b * c - b * d];

function cubicJet(first, second) {
  const result = Array(7).fill(zero);
  for (let i = Math.max(first.length, second.length) - 1; i >= 0; i--) {
    for (let j = 6; j >= 1; j--) result[j] = add(times(result[j], omega), times(result[j - 1], scale));
    result[0] = add(times(result[0], omega), [(second[i] ?? 0n) - (first[i] ?? 0n), 0n]);
  }
  return result;
}

const separatedAt = [0, 0];
function verifyFamily(k, s, m, c) {
  const z = k + s;
  const [first, second] = pair(m, c, z, k, 1);
  const [p, q] = verifyLow(m, c, z, k, 1);
  assert.deepEqual(p.slice(0, 12), q.slice(0, 12));
  assert.equal(variance(first), variance(second));
  const jet = cubicJet(p, q);
  const firstZero = (m + 3) % 6 === 1;
  const secondZero = (z - c + 6 * c) % 6 === 3;
  const order = 5 + Number(firstZero) + Number(secondZero);
  assert(order <= 6);
  for (let i = 0; i < order; i++) assert.deepEqual(jet[i], zero);
  assert.notDeepEqual(jet[order], zero);
  separatedAt[order - 5]++;
}

const finite = [[2, 7], [3, 5], [5, 4]].map(([k, m]) => [k, m, 3 * m + 8 + k + 1 + 3 * k + (m - 1) * k]);
assert.deepEqual(finite, [[2, 7, 50], [3, 5, 48], [5, 4, 56]]);
verifyFamily(3, 1, 5, 16);
for (let s = 2; s <= 30; s++) verifyFamily(2, s, s + 5, 4 * s + 11);
for (let v = 0; v <= 14; v++) verifyFamily(4, 2 + 3 * v, 5 + 3 * v, 23 + 20 * v);

console.log(`${formulas} full-polynomial coefficient and variance comparisons passed.`);
console.log(`${separatedAt[0]} fifth-order and ${separatedAt[1]} sixth-order exact cubic-root separations passed.`);
