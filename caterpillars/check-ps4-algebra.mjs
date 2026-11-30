import assert from "node:assert/strict";

function add(left, right, factor = 1n) {
  return Array.from({ length: Math.max(left.length, right.length) },
    (_, i) => (left[i] ?? 0n) + factor * (right[i] ?? 0n));
}

function multiply(left, right) {
  const coefficients = Array(left.length + right.length - 1).fill(0n);
  for (const [i, a] of left.entries()) {
    for (const [j, b] of right.entries()) coefficients[i + j] += a * b;
  }
  return coefficients;
}

function powers(polynomial, bound) {
  const results = [[1n]];
  for (let j = 1; j <= bound; j++) results.push(multiply(results[j - 1], polynomial));
  return results;
}

function trim(coefficients) {
  while (coefficients.length > 0 && coefficients.at(-1) === 0n) coefficients.pop();
  return coefficients;
}

function elementarySpecializations() {
  const polynomials = Array.from({ length: 5 }, () => Array(7).fill(0n));
  for (let subset = 0; subset < 16; subset++) {
    const entries = [0, 1, 2, 3].filter(c => (subset & (1 << c)) !== 0);
    polynomials[entries.length][entries.reduce((sum, c) => sum + c, 0)]++;
  }
  return polynomials.map(trim);
}

const maximum = 24;
const elementary = elementarySpecializations().map(polynomial => powers(polynomial, maximum));
const us = powers([0n, 1n, 1n], maximum);
const vs = powers([0n, 0n, 2n, 1n], maximum / 2);
const elementaryFirst = elementary[1][1];
const reduced = new Map();
const reducedInV = new Map();

function reducedCoefficients(j, h) {
  if (j < 3) return multiply(us[j], vs[h]);
  const key = `${j},${h}`;
  const known = reduced.get(key);
  if (known) return known;
  const reducedV2 = reducedCoefficients(j - 3, h + 2);
  const reducedUV = reducedCoefficients(j - 2, h + 1);
  const reducedV = reducedCoefficients(j - 3, h + 1);
  const reducedU2 = reducedCoefficients(j - 1, h);
  const product = trim(add(add(add(reducedV2, reducedUV, -1n), reducedV, -1n), reducedU2, 2n));
  reduced.set(key, product);
  return product;
}

function twoRemainderCoefficients(j, h) {
  if (h < 2) return multiply(us[j], vs[h]);
  const key = `${j},${h}`;
  const known = reducedInV.get(key);
  if (known) return known;
  const linear = add(twoRemainderCoefficients(j+1, h-1), twoRemainderCoefficients(j, h-1));
  const constant = add(twoRemainderCoefficients(j+3, h-2), twoRemainderCoefficients(j+2, h-2), -2n);
  const result = trim(add(linear, constant));
  reducedInV.set(key, result);
  return result;
}

function expandInQ(coefficients, m, epsilon) {
  const result = Array(6 * m + 1).fill(0n);
  for (const [degree, coefficient] of coefficients.entries()) {
    let binomial = 1n;
    for (let k = 0; k <= degree; k++) {
      result[3 * m + degree - 2 * k] += coefficient * binomial;
      binomial = binomial * BigInt(degree - k) / BigInt(k + 1);
    }
  }
  return trim(epsilon === 0 ? result : multiply(result, elementaryFirst));
}

function satisfiesNodeCondition(polynomial) {
  const value = [...polynomial];
  for (let i = value.length - 1; i >= 2; i--) {
    value[i - 1] -= value[i];
    value[i - 2] += value[i];
  }
  return (value[1] ?? 0n) === 0n;
}

function gcd(a, b) {
  a = a < 0n ? -a : a;
  b = b < 0n ? -b : b;
  while (b !== 0n) [a, b] = [b, a % b];
  return a;
}

function addToBasis(basis, original) {
  let row = [...original];
  while (true) {
    const pivot = row.findIndex(coefficient => coefficient !== 0n);
    if (pivot < 0) return;
    const oldRow = basis.get(pivot);
    if (!oldRow) {
      basis.set(pivot, row);
      return;
    }
    const current = row[pivot];
    const scale = oldRow[pivot];
    row = Array.from({ length: Math.max(row.length, oldRow.length) },
      (_, i) => scale * (row[i] ?? 0n) - current * (oldRow[i] ?? 0n));
    const divisor = row.reduce(gcd, 0n);
    if (divisor > 1n) row = row.map(coefficient => coefficient / divisor);
  }
}

let checked = 0;
for (let n = 0; n <= maximum; n++) {
  const m = Math.floor(n / 2);
  const epsilon = n % 2;
  const basis = new Map();
  for (let l = 0; 4 * l <= n; l++) {
    for (let k = 0; 4 * l + 3 * k <= n; k++) {
      for (let j = 0; 4 * l + 3 * k + 2 * j <= n; j++) {
        const i = n - 4 * l - 3 * k - 2 * j;
        const h = (i + k - epsilon) / 2;
        assert(Number.isInteger(h) && h >= 0 && h + j <= m);
        const direct = [i, j, k, l].map((power, degree) => elementary[degree + 1][power])
          .reduce(multiply);
        const normalized = reducedCoefficients(j, h);
        assert.deepEqual(twoRemainderCoefficients(j, h), normalized);
        assert.deepEqual(expandInQ(normalized, m, epsilon), direct);
        assert(satisfiesNodeCondition(normalized));
        if (m > 0 && epsilon === 0) assert.equal(normalized[m % 2 === 0 ? 1 : 0] ?? 0n, 0n);
        addToBasis(basis, direct);
        checked++;
      }
    }
  }
  assert.equal(basis.size, m === 0 ? 1 : 3 * m + epsilon - 1);
}

console.log(`Verified ${checked} homogeneous monomials and the exact ranks for degrees 0–${maximum}.`);
