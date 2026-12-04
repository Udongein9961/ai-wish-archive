import assert from "node:assert/strict";
import { add, multiplyByColors, specialization } from "./coloring-polynomial.mjs";

const colors = [0, 1, 2, 3];

function trim(polynomial) {
  const copy = [...polynomial];
  while (copy.length !== 0 && copy.at(-1) === 0n) copy.pop();
  return copy;
}

function localWeight(polynomial, color, count) {
  let row = multiplyByColors(polynomial, [color]);
  const leafColors = colors.filter(c => c !== color);
  for (let i = 0; i < count; i++) row = multiplyByColors(row, leafColors);
  return row;
}

function rootedVector(leafCounts) {
  let states;
  for (const count of leafCounts.toReversed()) {
    const previous = states;
    states = colors.map(c => {
      const prefix = previous ? previous.filter((_, j) => j !== c).reduce(add) : [1n];
      return trim(localWeight(prefix, c, count));
    });
  }
  return states;
}

function divideMonic(numerator, denominator) {
  if (numerator.length < denominator.length) return null;
  const difference = [...numerator];
  const quotient = Array(numerator.length - denominator.length + 1).fill(0n);
  for (let i = quotient.length - 1; i >= 0; i--) {
    const factor = difference[i + denominator.length - 1];
    quotient[i] = factor;
    for (let j = 0; j < denominator.length; j++) difference[i + j] -= factor * denominator[j];
  }
  return difference.some(coefficient => coefficient !== 0n) ? null : trim(quotient);
}

function decode(vector, order) {
  const star = rootedVector([order - 1]);
  if (vector.every((polynomial, i) => polynomial.join(",") === star[i].join(","))) return [order - 1];
  const minima = vector.map(polynomial => polynomial.findIndex(value => value !== 0n));
  const m = Math.min(...minima.slice(1).map((minimum, i) => minimum - i - 1));
  for (let excess = 0; excess <= 2; excess++) {
    const first = minima[0] - m - excess;
    const remaining = order - 1 - first;
    if (first < 0 || remaining < 2) continue;
    const allowed = vector.map((polynomial, c) => divideMonic(polynomial, localWeight([1n], c, first)));
    if (allowed.some(poly => poly === null)) continue;
    const total = allowed.reduce(add);
    if (total.some(coefficient => coefficient % 3n !== 0n)) continue;
    const tail = allowed.map(poly => trim(total.map((coefficient, i) => coefficient / 3n - (poly[i] ?? 0n))));
    if (tail.some(poly => poly.length === 0 || poly.some(coefficient => coefficient < 0n))) continue;
    const decoded = decode(tail, remaining);
    if (decoded) return [first, ...decoded];
  }
  return null;
}

function* leafSequences(length) {
  if (length === 1) {
    for (let e = 1; e <= 4; e++) yield [e];
    return;
  }
  for (const rest of leafSequences(length - 1)) {
    for (let e = 0; e <= 4; e++) yield [e, ...rest];
  }
}

let rootedCases = 0;
for (let length = 1; length <= 5; length++) {
  for (const leaves of leafSequences(length)) {
    const order = leaves.reduce((sum, amount) => sum + amount + 1, 0);
    assert.deepEqual(decode(rootedVector(leaves), order), leaves);
    rootedCases++;
  }
}

function* tailCompositions(order) {
  yield [order - 1];
  for (let first = 1; first <= order - 2; first++) {
    for (const rest of tailCompositions(order - first)) yield [first - 1, ...rest];
  }
}

const totalOrder = 56;
const signatures = new Set();
for (let n = 2; n <= 11; n++) {
  const e = totalOrder - n - 1;
  assert(e >= 3 * n + 10);
  for (const tail of tailCompositions(n)) {
    const parts = [e, ...tail].map(count => count + 1);
    const polynomial = specialization(parts);
    const signature = polynomial.join(",");
    assert(!signatures.has(signature));
    signatures.add(signature);
  }
}

const prime = 1_000_003;
for (let divisor = 2; divisor * divisor <= prime; divisor++) assert.notEqual(prime % divisor, 0);
assert(prime * prime < Number.MAX_SAFE_INTEGER);

function modPower(value, exponent) {
  let answer = 1;
  while (exponent > 0) {
    if (exponent % 2 === 1) answer = answer * value % prime;
    value = value * value % prime;
    exponent = Math.floor(exponent / 2);
  }
  return answer;
}

function addModRow(basis, row) {
  for (let i = 0; i < row.length; i++) {
    if (row[i] === 0) continue;
    const existing = basis.get(i);
    if (!existing) {
      const inverse = modPower(row[i], prime - 2);
      for (let j = i; j < row.length; j++) row[j] = row[j] * inverse % prime;
      basis.set(i, row);
      return;
    }
    const factor = row[i];
    for (let j = i; j < row.length; j++) {
      row[j] -= factor * existing[j] % prime;
      if (row[j] < 0) row[j] += prime;
    }
  }
}

function checkLinearIndependence(k, n) {
  const e = k === 3 ? 2 * n + 3 : 3 * n + 10;
  const count = k * ((k - 1) * n + 1);
  const basis = new Map();
  for (let x = 1; x < count + 20 && basis.size < count; x++) {
    const row = [];
    const palette = Array.from({ length: k }, (_, c) => modPower(x, c));
    const sum = palette.reduce((a, b) => a + b);
    for (const c of palette) {
      let next = c * modPower((sum - c) % prime, e) % prime;
      for (let j = 0; j < (k - 1) * n + 1; j++) {
        row.push(next);
        next = next * x % prime;
      }
    }
    addModRow(basis, row);
  }
  assert.equal(basis.size, count);
  return count;
}

let linearColumns = 0;
for (const k of [3, 4]) {
  for (let n = 1; n <= 12; n++) linearColumns += checkLinearIndependence(k, n);
}

const reconstructionPrime = 2n ** 127n - 1n;
const rem = (a) => (a % reconstructionPrime + reconstructionPrime) % reconstructionPrime;

// Lucas–Lehmer test for the prime used in the exact coefficient recovery.
let lucasLehmer = 4n;
for (let i = 0; i < 125; i++) lucasLehmer = rem(lucasLehmer ** 2n - 2n);
assert.equal(lucasLehmer, 0n);

function power(base, exponent) {
  let answer = 1n;
  for (let factor = rem(base); exponent > 0n; exponent /= 2n) {
    if (exponent % 2n === 1n) answer = rem(answer * factor);
    factor = rem(factor * factor);
  }
  return answer;
}

function modularSolve(polynomial, order, e, n) {
  const blockWidth = 3 * n + 1;
  const columns = 4 * blockWidth;
  const pivots = Array(columns);
  for (let x = 0n; x <= BigInt(3 * order); x++) {
    const palette = [1n, x, rem(x*x), rem(x*x*x)];
    const total = palette.reduce((sum, term) => sum + term);
    const row = [];
    for (const term of palette) {
      let value = rem(term * power(total - term, BigInt(e)));
      for (let j = 0; j < blockWidth; j++) {
        row.push(value);
        value = rem(value * x);
      }
    }
    let target = 0n;
    for (const coefficient of polynomial.toReversed()) target = rem(x * target + coefficient);
    row.push(target);
    for (let j = 0; j <= columns; j++) {
      if (row[j] === 0n) continue;
      if (j === columns) return null;
      if (pivots[j]) {
        const multiple = row[j];
        for (let k = j; k <= columns; k++) row[k] = rem(row[k] - multiple * pivots[j][k]);
      } else {
        const inverse = power(row[j], reconstructionPrime - 2n);
        for (let k = j; k <= columns; k++) row[k] = rem(row[k] * inverse);
        pivots[j] = row;
        break;
      }
    }
  }
  if (pivots.includes(undefined)) return null;
  const solution = Array(columns);
  for (let j = columns - 1; j >= 0; j--) {
    let value = pivots[j][columns];
    for (let k = j + 1; k < columns; k++) value = rem(value - pivots[j][k] * solution[k]);
    solution[j] = value;
  }
  return Array.from({ length: 4 }, (_, c) =>
    trim(solution.slice(c * blockWidth, (c + 1) * blockWidth)));
}

function decodeUnrooted(polynomial) {
  const count = polynomial.reduce((sum, value) => sum + value) / 4n;
  let order = 1, powerOfThree = 1n;
  while (powerOfThree < count) {
    order++;
    powerOfThree *= 3n;
  }
  assert.equal(powerOfThree, count);
  assert(powerOfThree < reconstructionPrime);
  const results = [];
  for (let n = 2; ; n++) {
    const e = order - n - 1;
    if (e < 3 * n + 10) break;
    const allowed = modularSolve(polynomial, order, e, n);
    if (!allowed || allowed.some(poly => poly.reduce((sum, value) => sum + value, 0n) !== 3n ** BigInt(n))) {
      continue;
    }
    const total = allowed.reduce(add);
    if (total.some(coefficient => coefficient % 3n !== 0n)) continue;
    const pinned = allowed.map(poly => trim(total.map((coefficient, i) =>
      coefficient / 3n - (poly[i] ?? 0n))));
    if (pinned.some(poly => poly.length === 0 || poly.some(coefficient => coefficient < 0n))) continue;
    const tail = decode(pinned, n);
    if (!tail) continue;
    const result = [e, ...tail];
    if (specialization(result.map(leaves => leaves + 1)).join(',') === polynomial.join(',')) {
      results.push(result);
    }
  }
  return results;
}

const unrootedExamples = [[28, 0, 0, 1, 1], [31, 2, 0, 2], [38, 1, 0, 3, 1]];
for (const example of unrootedExamples) {
  const polynomial = specialization(example.map(leaves => leaves + 1));
  assert.deepEqual(decodeUnrooted(polynomial), [example]);
}
console.log(`Decoded ${rootedCases} rooted vectors; separated ${signatures.size} dominant caterpillars of order ${totalOrder}; certified ${linearColumns} columns in 24 finite-field rank checks.`);
console.log(`Reconstructed ${unrootedExamples.length} caterpillars directly from their single P4, with unknown distinguished endpoint leaf count.`);
