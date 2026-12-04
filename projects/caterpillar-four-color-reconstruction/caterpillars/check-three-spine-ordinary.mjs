import assert from "node:assert/strict";
import { specialization, spineTwoColors } from "./coloring-polynomial.mjs";

function cubicJet(polynomial) {
  const remainder = [...polynomial];
  const lowerCoefficients = [1n, 2n, 3n, 2n];
  for (let k = remainder.length - 1; k >= 4; k--) {
    const high = remainder[k];
    for (let j = 0; j < 4; j++) remainder[k - 4 + j] -= high * lowerCoefficients[j];
  }
  return Array.from({ length: 4 }, (_, i) => remainder[i] ?? 0n);
}

function statistic(parts, order) {
  const polynomial = specialization(parts);
  let count = 0n;
  let second = 0n;
  for (const [power, coefficient] of polynomial.entries()) {
    count += coefficient;
    second += coefficient * BigInt(2 * power - 3 * order) ** 2n;
  }
  assert.equal(count, 4n * 3n ** BigInt(order - 1));
  const shifts = parts.map(part => BigInt(part - 4));
  let quadratic = 0n;
  for (let i = 0; i < parts.length; i++) {
    quadratic += 9n * shifts[i] * shifts[i];
    for (let j = i + 1; j < parts.length; j++) {
      quadratic += (j - i === 1 ? -6n : 2n) * shifts[i] * shifts[j];
    }
  }
  const distance = 72n * BigInt(order - parts.length) + quadratic;
  assert.equal(81n * second, 5n * count * distance);
  return { polynomial, distance, quadratic };
}

function checkCoefficients(parts, polynomial) {
  const [a, b, c] = parts;
  if (parts.length === 1) return;
  if (parts.length === 2) {
    if (a >= 3 && b >= 3) {
      assert.equal(polynomial[3], BigInt(2 + Number(a === 3) + Number(b === 3)));
    }
    return;
  }
  assert.equal(polynomial[2], BigInt(b === 1));
  if (b === 1) return;
  const q3 = Number(b === 2) + Number(a === 2 && c === 2);
  assert.equal(polynomial[3], BigInt(q3));
  if (q3 !== 0) return;
  const endTwo = a === 2 || c === 2;
  const other = a === 2 ? c : a;
  const q4 = 1 + Number(b === 3) + (endTwo ? 2 + Number(other === 3) : 0);
  assert.equal(polynomial[4], BigInt(q4));
  if (endTwo || b === 3) return;
  const k = Number(a === 3) + Number(c === 3);
  assert.equal(polynomial[5], BigInt(b + 1 + Number(b === 4) + 2 * k + Number(k === 2)));
}

function* compositions(order) {
  yield [order];
  for (let a = 2; 2 * a <= order; a++) yield [a, order - a];
  for (let a = 2; 2 * a < order; a++) {
    for (let c = a; a + c < order; c++) yield [a, order - a - c, c];
  }
}

let cases = 0;
let jets = 0;
for (let order = 1; order <= 48; order++) {
  const seen = new Set();
  const residues = new Map();
  for (const parts of compositions(order)) {
    const { polynomial, distance } = statistic(parts, order);
    const jet = cubicJet(polynomial);
    checkCoefficients(parts, polynomial);
    if (parts.length === 3 && parts.every(part => part >= 3)) {
      const [a, b, c] = parts;
      const alternating = spineTwoColors(3, a + c - 2, b - 1);
      assert.deepEqual(jet, cubicJet(alternating));
      const key = jet.join(",");
      if (residues.has(key)) assert.equal(b % 6, residues.get(key));
      else residues.set(key, b % 6);
      jets++;
    }
    const signature = `${distance}|${polynomial.slice(0, 6).join(",")}|${jet.join(",")}`;
    assert(!seen.has(signature));
    seen.add(signature);
    cases++;
  }
}

const acrossThree = statistic([4, 5, 4], 13);
const offCenter = statistic([4, 4, 5], 13);
assert.equal(acrossThree.quadratic, offCenter.quadratic);
assert.deepEqual(acrossThree.polynomial.slice(0, 6), offCenter.polynomial.slice(0, 6));
assert.notDeepEqual(cubicJet(acrossThree.polynomial), cubicJet(offCenter.polynomial));

console.log(`Checked ${cases} caterpillars of orders 1–48, including ${jets} cubic-root jets.`);
