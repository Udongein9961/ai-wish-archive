import assert from "node:assert/strict";
import { specialization, spineTwoColors } from './coloring-polynomial.mjs';

function mul(left, right) {
  const product = Array(left.length + right.length - 1).fill(0n);
  for (let i = 0; i < left.length; i++) {
    for (let j = 0; j < right.length; j++) product[i + j] += left[i] * right[j];
  }
  return product;
}

function remainder(polynomial, modulus) {
  const degree = modulus.length - 1;
  const remaining = [...polynomial];
  for (let i = remaining.length - 1; i >= degree; i--) {
    const leading = remaining[i];
    if (leading === 0n) continue;
    for (let j = 0; j < degree; j++) remaining[i - degree + j] -= leading * modulus[j];
  }
  return Array.from({ length: degree }, (_, i) => remaining[i] ?? 0n);
}

function* words(length, low, high, prefix = []) {
  if (prefix.length === length) {
    yield prefix;
    return;
  }
  for (let part = low; part <= high; part++) yield* words(length, low, high, [...prefix, part]);
}

const cyclotomics = new Map([[2, [1n, 1n]], [3, [1n, 1n, 1n]], [4, [1n, 0n, 1n]], [6, [1n, -1n, 1n]]]);
let prefixChecks = 0;
for (let length = 1; length <= 5; length++) {
  for (const parts of words(length, 1, 4)) {
    if (length > 1 && (parts[0] === 1 || parts.at(-1) === 1)) continue;
    const order = parts.reduce((sum, part) => sum + part);
    for (const [k, divisors] of [[3, [3]], [4, [2, 4]], [6, [2, 3, 6]]]) {
      const polynomial = specialization(parts, k);
      for (const d of divisors) {
        let prefix = 0;
        let cuts = 0;
        for (const part of parts.slice(0, -1)) {
          prefix += part;
          if (prefix % d === 0) cuts++;
        }
        const expected = order % d === 0
          ? (-1n) ** BigInt(order - 1) * BigInt(k) * (1n - BigInt(k)) ** BigInt(cuts)
          : 0n;
        const actual = remainder(polynomial, cyclotomics.get(d));
        assert.deepEqual(actual, [expected, ...Array(actual.length - 1).fill(0n)]);
        prefixChecks++;
      }
    }
  }
}

const phi3 = cyclotomics.get(3);
const extendedModulus = Array.from({ length: 5 }).reduce((product) => mul(product, phi3), [1n]);
const extendedJets = new Map();
let extendedChecks = 0;
let extendedPhaseTies = 0;
let state = 20261129;
function nextLeaf() {
  state = (Math.imul(state, 1664525) + 1013904223) >>> 0;
  return 4 + ((state >>> 12) % 17);
}
for (const length of [2, 4, 6, 8, 10, 12]) {
  const samples = [...words(length, 5, 6)];
  for (let sample = 0; sample < 200; sample++) {
    const parts = Array.from({ length }, () => nextLeaf() + 1);
    parts[sample % length] = 5;
    const alternatingDifference = parts.reduce((sum, part, i) => sum + (i % 2 === 0 ? part : -part), 0);
    if (sample % 2 === 0) {
      const adjusted = (sample % length + 1) % length;
      const sign = adjusted % 2 === 0 ? 1 : -1;
      parts[adjusted] += ((-sign * alternatingDifference) % 6 + 6) % 6;
    }
    samples.push(parts);
  }
  for (const parts of samples) {
    let a = 0;
    let b = 0;
    for (const [i, part] of parts.entries()) {
      if (i % 2 === 0) a += part - 1;
      else b += part - 1;
    }
    const polynomial = specialization(parts);
    const jet = remainder(polynomial, extendedModulus);
    const key = `${length}:${a + b}:${jet.join(',')}`;
    const target = [Math.min(a, b), Math.max(a, b)];
    if (extendedJets.has(key)) assert.deepEqual(extendedJets.get(key), target);
    else extendedJets.set(key, target);
    extendedChecks++;
    if ((a - b) % 6 === 0 && parts.includes(5)) extendedPhaseTies++;
  }
}

let jetChecks = 0;
let exceptionalEven = 0;
let exceptionalOdd = 0;
for (let length = 1; length <= 6; length++) {
  const odd = length % 2 === 1;
  const minimumPart = odd ? 5 : 6;
  let modulus = [1n];
  for (let j = 1; j < minimumPart; j++) modulus = mul(modulus, phi3);
  const seen = new Map();
  for (const parts of words(length, minimumPart, minimumPart + 3)) {
    let x = 0;
    let y = 0;
    for (let i = 0; i < length; i++) {
      if (i % 2 === 0) y += parts[i] - 1;
      else x += parts[i] - 1;
    }
    const polynomial = specialization(parts);
    assert.equal(polynomial.findIndex(value => value !== 0n), length + Math.floor(length / 2));
    const jet = remainder(polynomial, modulus);
    assert.deepEqual(jet, remainder(spineTwoColors(length, y, x), modulus));
    const key = `${x + y}:${jet.join(",")}`;
    const recovered = odd ? [x, y] : [Math.min(x, y), Math.max(x, y)];
    if (seen.has(key)) assert.deepEqual(seen.get(key), recovered);
    else seen.set(key, recovered);
    if (!odd && (x - y) % 6 === 0) exceptionalEven++;
    if (odd && ((x - y) % 6 + 6) % 6 === 2) exceptionalOdd++;
    jetChecks++;
  }
}

function* subsets(length, count, prefix = []) {
  if (prefix.length === count) {
    yield prefix;
    return;
  }
  const start = (prefix.at(-1) ?? 0) + 1;
  for (let i = start; i <= length - (count - prefix.length - 1); i++) {
    yield* subsets(length, count, [...prefix, i]);
  }
}

function centeredMoments(polynomial, order) {
  let count = 0n;
  let second = 0n;
  let fourth = 0n;
  for (const [weight, coefficient] of polynomial.entries()) {
    const square = BigInt(2 * weight - 3 * order) ** 2n;
    count += coefficient;
    second += coefficient * square;
    fourth += coefficient * square * square;
  }
  return { count, second, fourth };
}

function relativeBoundary(length, marks, delta) {
  let sum = 0n;
  for (const [i, position] of marks.entries()) {
    const leftCoefficient = 6n * delta * BigInt(2 * i + 1) - 19n;
    const rightCoefficient = 6n * delta * BigInt(2 * (marks.length - i) - 1) - 19n;
    const reverse = length + 1 - position;
    sum += leftCoefficient * (-1n) ** BigInt(position) * 3n ** BigInt(length - position);
    sum += rightCoefficient * (-1n) ** BigInt(reverse) * 3n ** BigInt(length - reverse);
  }
  return sum;
}

let sparseChecks = 0;
let translationChecks = 0;
for (let length = 1; length <= 9; length++) {
  const scale = 3n ** BigInt(length);
  for (const mark of [3, 5, 6, 8]) {
    const delta = BigInt(mark - 4);
    for (let cardinality = 0; cardinality <= Math.min(length, 4); cardinality++) {
      const seen = new Map();
      const templates = new Map();
      for (const marks of subsets(length, cardinality)) {
        const parts = Array(length).fill(4);
        for (const position of marks) parts[position - 1] = mark;
        const order = 4 * length + (mark - 4) * cardinality;
        const { count, second, fourth } = centeredMoments(specialization(parts), order);
        let distanceSum = 0n;
        for (let i = 0; i < marks.length; i++) {
          for (let j = i + 1; j < marks.length; j++) {
            const distance = BigInt(marks[j] - marks[i]);
            distanceSum += (-1n) ** distance * 3n ** (BigInt(length) - distance);
          }
        }
        assert.equal(9n * scale * second,
          5n * count * (8n * BigInt(order - length) * scale
            + delta ** 2n * (BigInt(cardinality) * scale + 2n * distanceSum)));
        const word = marks.join(",");
        const reverse = marks.map(i => length + 1 - i).reverse().join(",");
        const canonical = word < reverse ? word : reverse;
        const key = `${second},${fourth}`;
        if (seen.has(key)) assert.equal(seen.get(key), canonical);
        else seen.set(key, canonical);
        const template = marks.map(i => i - marks[0]).join(",");
        const positionTerm = relativeBoundary(length, marks, delta);
        if (templates.has(template)) {
          const sample = templates.get(template);
          assert.equal(9n * scale * (fourth - sample.fourth),
            16n * delta * count * (positionTerm - sample.positionTerm));
          translationChecks++;
        } else {
          templates.set(template, { fourth, positionTerm });
        }
        sparseChecks++;
      }
    }
  }
}

console.log(`${prefixChecks} root-evaluation checks for k=3,4,6.`);
console.log(`${jetChecks} cubic-root jet checks, including ${exceptionalEven} even-spine and ${exceptionalOdd} odd-spine exceptional residues.`);
console.log(`${extendedChecks} four-leaf even-spine checks, including ${extendedPhaseTies} phase ties with a four-leaf position.`);
console.log(`${sparseChecks} sparse marking checks, including ${translationChecks} fourth-moment translation comparisons.`);
