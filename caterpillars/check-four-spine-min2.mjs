import assert from "node:assert/strict";
import { specialization, spineTwoColors } from "./coloring-polynomial.mjs";

const words = Array.from({ length: 256 }, (_, n) =>
  Array.from({ length: 4 }, (_, i) => (n >> (2 * i)) & 3)).filter(
  word => word.slice(1).every((color, i) => color !== word[i]));
const chooseTwo = n => n * (n - 1) / 2;

function lowCoefficients(leaves) {
  let q6 = 0;
  let q7 = 0;
  let q8 = 0;
  for (const word of words) {
    let degree = 0;
    let linear = 0;
    let quadratic = 0;
    for (let i = 0; i < 4; i++) {
      const color = word[i];
      const e = leaves[i];
      degree += color === 0 ? e : color;
      if (color !== 1) linear += e;
      if (color !== 2) quadratic += e;
    }
    if (degree === 6) {
      q6++;
      q7 += linear;
      q8 += chooseTwo(linear) + quadratic;
    } else if (degree === 7) {
      q7++;
      q8 += linear;
    } else if (degree === 8) q8++;
  }
  return [q6, q7, q8];
}

function variance([a, b, c, d]) {
  return 27 * (a * a + b * b + c * c + d * d) - 18 * (a * b + b * c + c * d) +
    6 * (a * c + b * d) - 2 * a * d;
}

const add = ([a, b], [c, d]) => [a + c, b + d];
const scale = ([a, b], factor) => [a * factor, b * factor];
const multiply = ([a, b], [c, d]) => [a * c - b * d, a * d + b * c - b * d];
const rootPowers = [[1n, 0n], [0n, 1n], [-1n, -1n]];
const phases = [[1n, 0n], [1n, 1n], [0n, 1n], [-1n, 0n], [-1n, -1n], [0n, -1n]];
const A = [1n, -1n];

function rootedTaylorTwo(poly) {
  let result = [0n, 0n];
  for (let k = 2; k < poly.length; k++) {
    result = add(result, scale(rootPowers[(k - 2) % 3], BigInt(chooseTwo(k)) * poly[k]));
  }
  return result;
}

let endpointJets = 0;
for (let b = 3; b <= 11; b++) {
  for (let c = 3; c <= 11; c++) {
    for (let d = 3; d <= 11; d++) {
      const x = 2 + c;
      const y = b + d;
      const full = specialization([3, b + 1, c + 1, d + 1]);
      const alternating = spineTwoColors(4, x, y);
      const special = full.map((coefficient, k) => coefficient - (alternating[k] ?? 0n));
      let expected = scale(add(phases[x % 6], multiply(rootPowers[2], phases[y % 6])), -1n);
      for (let n = 0; n < x + y; n++) expected = multiply(expected, A);
      assert.deepEqual(rootedTaylorTwo(special), expected);
      const [q6, q7, q8] = lowCoefficients([2, b, c, d]);
      assert.deepEqual([q6, q7, q8].map(BigInt), full.slice(6, 9));
      endpointJets++;
    }
  }
}

function orient(leaves) {
  const [a, b, c, d] = leaves;
  if ((a !== 2 && d === 2 && b !== 2 && c !== 2) ||
      (c === 2 && a !== 2 && b !== 2 && d !== 2) ||
      (c === 2 && d === 2 && a !== 2 && b !== 2) ||
      (b === 2 && d === 2 && a !== 2 && c !== 2)) return leaves.toReversed();
  return leaves;
}

function classifiedSignature(leaves) {
  const [a, b, c, d] = orient(leaves);
  const total = a + b + c + d;
  const [j, q7, q8] = lowCoefficients([a, b, c, d]);
  assert.equal(j, 2 + Number(a === 2) + 2 * Number(b === 2) + 2 * Number(c === 2) +
    Number(d === 2) + Number(a === 2 && c === 2) + Number(b === 2 && d === 2));
  let k;
  if (j === 3) k = 10 + c + 2 * Number(b === 3) + 3 * Number(c === 3) + Number(d === 3);
  if (j === 4 && b === 2) k = 14 + c + d + Number(a === 3) + 2 * Number(c === 3) + 2 * Number(d === 3);
  if (j === 4 && a === 2) k = 16 + b + c + 3 * Number(b === 3) + 3 * Number(c === 3);
  if (j === 6 && a !== 2) k = 26 + a + d + 2 * Number(a === 3) + 2 * Number(d === 3);
  if (j === 6 && a === 2) k = 28 + b + 2 * Number(b === 3) + Number(d === 3);
  if (k !== undefined) assert.equal(q7 - total, k);
  if (j === 4 && b === 2) {
    const correction = Number(a === 3) * (c + 5 + Number(c === 3)) + Number(a === 4) +
      Number(c === 3) * (a + 12) + 2 * Number(c === 4) + 14 * Number(d === 3) + 2 * Number(d === 4);
    assert.equal(q8, 39 + (a * a + 13 * a) / 2 + c * c + d * d + a * c + 9 * (c + d) + correction);
  }
  const key = [total, j, q7, q8, variance([a - 3, b - 3, c - 3, d - 3])];
  if (j === 3) {
    const x = BigInt(2 + c);
    const y = BigInt(b + d);
    const u = phases[Number(x % 6n)];
    const v = phases[Number(y % 6n)];
    const second = add(add(scale(u, 2n * x), scale(v, 2n * y)),
      scale(multiply(A, add(u, multiply(rootPowers[2], v))), -1n));
    key.push(...add(u, v), ...second);
  }
  const singleInternal = j === 4 && b === 2;
  const threeCount = Number(c === 3) + Number(d === 3);
  return { key: key.join(","), leaves: [a, b, c, d], singleInternal, threeCount };
}

const bounds = new Map();
let tested = 0;
let undecided = 0;
for (let a = 2; a <= 25; a++) {
  for (let b = 2; b <= 25; b++) {
    for (let c = 2; c <= 25; c++) {
      for (let d = 2; d <= 25; d++) {
        if (Math.min(a, b, c, d) !== 2 || a > d || (a === d && b > c)) continue;
        const current = classifiedSignature([a, b, c, d]);
        const earlier = bounds.get(current.key);
        if (earlier) {
          assert(current.singleInternal && earlier.singleInternal && current.threeCount !== earlier.threeCount);
          const first = specialization(earlier.leaves.map(e => e + 1));
          const second = specialization(current.leaves.map(e => e + 1));
          assert.notEqual(first[9], second[9]);
          console.log(`Residual pair ${earlier.leaves} / ${current.leaves}: q9 = ${first[9]} / ${second[9]}.`);
          undecided++;
        } else bounds.set(current.key, current);
        tested++;
      }
    }
  }
}

const finiteVarianceTies = [];
let finiteCases = 0;
for (let a = 4; a <= 13; a++) {
  if (a === 5) continue;
  const shift = a === 4 ? 1 : 2;
  const upper = a === 4 ? 15 : 20 - a;
  for (let sum = 7; sum <= upper; sum++) {
    const first = [a, 2, 3, sum - 3];
    for (let c = 4; c <= sum + shift - 4; c++) {
      const second = [a - shift, 2, c, sum + shift - c];
      finiteCases++;
      if (variance(first.map(e => e - 3)) !== variance(second.map(e => e - 3))) continue;
      const firstQ = lowCoefficients(first)[2];
      const secondQ = lowCoefficients(second)[2];
      assert.notEqual(firstQ, secondQ);
      finiteVarianceTies.push([first, second, firstQ, secondQ]);
    }
  }
}
assert.equal(finiteCases, 201);
assert.deepEqual(finiteVarianceTies, [
  [[4, 2, 3, 6], [3, 2, 6, 4], 228, 236],
  [[6, 2, 3, 8], [4, 2, 4, 9], 304, 306],
]);

console.log(`${endpointJets} exact cubic endpoint jets and q6–q8 coefficient checks.`);
console.log(`${tested} reflection classes with minimum 2; ${undecided} residual pair for these signatures.`);
console.log(`${finiteCases} proof-reduced pairs checked; both variance ties are separated by q8.`);
