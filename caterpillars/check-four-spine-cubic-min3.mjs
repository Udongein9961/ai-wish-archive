import assert from "node:assert/strict";
import { specialization, spineTwoColors } from "./coloring-polynomial.mjs";

const add = ([a, b], [c, d]) => [a + c, b + d];
const scale = ([a, b], k) => [a * k, b * k];
const mul = ([a, b], [c, d]) => [a * c - b * d, a * d + b * c - b * d];
const conj = ([a, b]) => [a - b, -b];
const one = [1n, 0n];
const omega = [0n, 1n];
const rho = [1n, 1n];
const rootPowers = [one, omega, [-1n, -1n]];
const A = [1n, -1n];
const Aprime = [-3n, -1n];

function power(base, exponent) {
  let answer = one;
  for (let k = 0; k < exponent; k++) answer = mul(base, answer);
  return answer;
}

function rootPhase(exponent) {
  return power(rho, (exponent % 6 + 6) % 6);
}

function taylor(polynomial, k) {
  let result = [0n, 0n];
  for (let n = k; n < polynomial.length; n++) {
    let choose = 1n;
    for (let i = 0; i < k; i++) choose = choose * BigInt(n - i) / BigInt(i + 1);
    result = add(result, scale(rootPowers[(n - k) % 3], polynomial[n] * choose));
  }
  return result;
}

function fourTimesCorrection(leafCounts, x, y, coefficients) {
  const T = x + y;
  const alternating = spineTwoColors(4, x, y);
  const special = coefficients.map((value, i) => value - (alternating[i] ?? 0n));
  const third = taylor(special, 3);
  const fourth = taylor(special, 4);
  const derivative = add(scale(mul(rootPowers[2], A), 6n), scale(Aprime, BigInt(T)));
  const numerator = mul(scale(omega, -3n), add(mul(A, fourth), scale(mul(derivative, third), -1n)));
  const denominator = scale(mul(power(A, T + 1), rootPhase(x)), 4n);
  const squaredNorm = mul(denominator, conj(denominator))[0];
  const [a, b] = mul(numerator, conj(denominator));
  const timesFour = 2n * (2n * a - b);
  assert.equal(timesFour % squaredNorm, 0n);
  const actual = timesFour / squaredNorm;
  let expected = 0n;
  for (const [i, e] of leafCounts.entries()) {
    if (e > 4) continue;
    expected += e === 3 ? -15n : 6n;
    if (i === 0 || i === 3) continue;
    const difference = i === 1 ? leafCounts[3] - leafCounts[2] : leafCounts[0] - leafCounts[1];
    const [a, b] = rootPhase(difference);
    expected += e === 3 ? -15n * a - 6n * b : 3n * (2n * a - b);
  }
  assert.equal(actual, expected);
  assert(actual >= -102n && actual <= 36n);
}

const signatures = new Map();
let checked = 0;
let resonant = 0;
for (let a = 3; a <= 10; a++) {
  for (let b = 3; b <= 10; b++) {
    for (let c = 3; c <= 10; c++) {
      for (let d = 3; d <= 10; d++) {
        const leaves = [a, b, c, d];
        const polynomial = specialization(leaves.map(e => e + 1));
        const x = a + c;
        const y = b + d;
        const jets = Array.from({ length: 5 }, (_, i) => taylor(polynomial, i));
        const key = `${x + y}|${jets.flat().join(",")}`;
        const alternating = [Math.min(x, y), Math.max(x, y)];
        if (signatures.has(key)) assert.deepEqual(signatures.get(key), alternating);
        else signatures.set(key, alternating);
        if ((x - y) % 6 === 0) {
          fourTimesCorrection(leaves, x, y, polynomial);
          resonant++;
        }
        checked++;
      }
    }
  }
}
console.log(`Checked ${checked} four-spine jets and ${resonant} resonant correction formulas.`);
