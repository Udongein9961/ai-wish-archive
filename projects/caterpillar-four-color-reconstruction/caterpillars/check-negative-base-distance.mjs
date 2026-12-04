import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';

const mass = coefficients => coefficients.reduce((total, coefficient) => total + coefficient, 0);
function value(coefficients, base) {
  return coefficients.reduceRight((current, coefficient) => current * -BigInt(base) + BigInt(coefficient), 0n);
}

function canonical(integer, base) {
  const digits = [];
  const b = BigInt(base);
  while (integer !== 0n) {
    const digit = (integer % b + b) % b;
    digits.push(Number(digit));
    integer = (digit - integer) / b;
  }
  return digits;
}

function normalize(coefficients, base) {
  const digits = coefficients.slice();
  let losses = 0;
  for (let i = 0; i < digits.length; i++) {
    while (digits[i] >= base) {
      digits[i] -= base;
      if (digits[i + 1] > 0) {
        digits[i + 1]--;
        losses++;
      } else {
        digits[i + 1] = base - 1;
        digits[i + 2] = (digits[i + 2] ?? 0) + 1;
      }
    }
  }
  while (digits.at(-1) === 0) digits.pop();
  return { digits, losses };
}

function* coefficientVectors(length, budget, prefix = []) {
  if (prefix.length === length) yield prefix;
  else for (let digit = 0; digit <= budget; digit++) {
    yield* coefficientVectors(length, budget - digit, [...prefix, digit]);
  }
}

let arithmeticChecks = 0, reverseChecks = 0;
for (let base = 2; base <= 7; base++) {
  for (const coefficients of coefficientVectors(6, 9)) {
    const integer = value(coefficients, base);
    const standard = canonical(integer, base);
    const { digits, losses } = normalize(coefficients, base);
    assert.deepEqual(digits, standard);
    assert.equal(mass(coefficients) - mass(digits), losses * (base + 1));
    for (const prefix of [-1, 0, 1]) {
      const index = digits.findIndex((digit, i) => i >= prefix + 2 && digit === base - 1 && digits[i + 1] > 0);
      if (index >= 0) {
        const alternative = digits.slice();
        alternative[index - 1] += base;
        alternative[index] -= base - 1;
        alternative[index + 1]--;
        assert.equal(mass(alternative), mass(digits));
        assert.equal(value(alternative, base), integer);
        assert.deepEqual(alternative.slice(0, prefix + 1), digits.slice(0, prefix + 1));
        reverseChecks++;
      } else if (losses === 0 && coefficients.slice(0, prefix + 1).every((c, i) => c === (digits[i] ?? 0))) {
        assert(coefficients.every((c, i) => c === (digits[i] ?? 0)));
      }
    }
    arithmeticChecks++;
  }
}

function distanceComplement(points) {
  const H = points.at(-1);
  const coefficients = Array(H).fill(0);
  for (let i = 0; i < points.length; i++) for (let j = i + 1; j < points.length; j++) {
    coefficients[H - points[j] + points[i]]++;
  }
  return coefficients;
}

const repeatedDistance = distanceComplement([0, 1, 2, 5, 11, 23, 47, 95]);
assert.equal(repeatedDistance.filter(c => c === 2).length, 1);
assert(repeatedDistance.every((c, i) => c < 3 && !(c === 2 && repeatedDistance[i + 1] > 0)));
for (const [X, Y] of [
  [[0, 1, 4, 5, 6, 10, 11, 13], [0, 1, 2, 3, 4, 7, 10, 13]],
  [[0, 1, 2, 7, 8, 13, 15, 20], [0, 1, 2, 5, 6, 10, 12, 20]],
]) {
  const a = normalize(distanceComplement(X), 3), b = normalize(distanceComplement(Y), 3);
  assert.deepEqual(a, b);
  assert.equal(mass(a.digits), 20);
}

function moments(parts, k) {
  const order = parts.reduce((sum, part) => sum + part, 0);
  return specialization(parts, k).reduce((row, coefficient, i) => {
    const centeredSquare = BigInt(2 * i - (k - 1) * order) ** 2n;
    row.count += coefficient;
    row.second += coefficient * centeredSquare;
    row.fourth += coefficient * centeredSquare * centeredSquare;
    return row;
  }, { count: 0n, second: 0n, fourth: 0n });
}

let varianceChecks = 0, placementChecks = 0;
for (const k of [4, 5, 6, 7, 8, 9, 10]) for (const r of [3, k + 1, k + 2]) {
  const d = BigInt(r - k), b = BigInt(k - 1), colors = BigInt(k), colorMoment = colors * colors - 1n;
  const power = n => (-b) ** BigInt(n);
  for (const positions of [[0], [0, 1, 4], [0, 2, 5, 10]]) {
    const H = positions.at(-1), extra = 5, length = H + extra + 1;
    const scale = length + 1;
    const evaluations = [];
    for (const left of [0, 1, 3, 5]) {
      const right = extra - left;
      const marks = new Set(positions.map(i => i + left));
      const parts = Array.from({ length }, (_, i) => marks.has(i) ? r : k);
      const leafCount = BigInt(parts.reduce((sum, part) => sum + part - 1, 0));
      const actual = moments(parts, k);
      const energy = value(distanceComplement(positions), k - 1);
      const RHS = colorMoment * (d*d*(BigInt(positions.length)*power(H) + 2n*energy) +
        colors * (colors - 2n) * leafCount * power(H));
      assert.equal(3n * b*b * power(H) * actual.second, actual.count * RHS);
      varianceChecks++;
      const boundary = positions.reduce((total, u, i) => {
        const kappa = (colors*colors - 4n)*d*BigInt(2*i+1) - (4n*colors*colors - 5n*colors - 6n);
        const forward = power(scale - left - 1 - u);
        const reflected = power(scale - right - 1 - H + positions.at(-1 - i));
        return total + kappa * (forward + reflected);
      }, 0n);
      evaluations.push({ actual, boundary });
    }
    const first = evaluations[0];
    for (const next of evaluations.slice(1)) {
      assert.equal(first.actual.count, next.actual.count);
      assert.equal(30n * b*b * power(scale) * (first.actual.fourth - next.actual.fourth),
        16n * first.actual.count * d * colorMoment * (first.boundary - next.boundary));
      placementChecks++;
    }
  }
}
console.log({ arithmeticChecks, reverseChecks, varianceChecks, placementChecks });
