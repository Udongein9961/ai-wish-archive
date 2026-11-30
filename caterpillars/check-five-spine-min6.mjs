import assert from "node:assert/strict";
import { specialization, spineTwoColors } from "./coloring-polynomial.mjs";

const positive = [];
function visit(word) {
  if (word.length === 5) positive.push(word);
  else for (const color of [1, 2, 3]) {
    if (color !== word.at(-1)) visit([...word, color]);
  }
}
visit([]);
const sum = xs => xs.reduce((a, b) => a + b, 0);
const buckets = Array.from({ length: 7 }, (_, k) => positive.filter(word => sum(word) === k + 7));
assert.deepEqual(buckets.map(group => group.length), [1, 3, 13, 14, 13, 3, 1]);
const indices = [0, 1, 2, 3, 4];
const matrix = indices.map(i => indices.map(j =>
  buckets[2].filter(word => word[i] !== 1 && word[j] !== 1).length));
assert.deepEqual(matrix, [[7, 2, 5, 4, 3], [2, 8, 3, 6, 4], [5, 3, 8, 3, 5],
  [4, 6, 3, 8, 2], [3, 4, 5, 2, 7]]);
assert.deepEqual(indices.map(i => buckets[2].filter(word => word[i] !== 2).length), [8, 8, 9, 8, 8]);
assert.deepEqual(indices.map(i => buckets[3].filter(word => word[i] !== 1).length), [9, 8, 10, 8, 9]);

function choose(n, k) {
  let value = 1n;
  for (let j = 1n; j <= k; j++) value = value * (n - j + 1n) / j;
  return value;
}

function distanceForm(v) {
  let value = 0;
  for (const i of indices) {
    for (const j of indices) value += (-3) ** (4 - Math.abs(i - j)) * v[i] * v[j];
  }
  return value;
}

function check(leaves) {
  const [a, b, c, d, e] = leaves.map(BigInt);
  const polynomial = specialization(leaves.map(count => count + 1));
  const A = a + c + e;
  const B = b + d;
  const s = a + e;
  const x = a - e;
  const y = b - d;
  assert.equal(polynomial[8], B + 3n);
  const evenFour = BigInt(b === 4n) + BigInt(d === 4n);
  assert.equal(polynomial[9], choose(B, 2n) + 2n * A + 2n * B + 13n + evenFour);
  const expected10 = choose(B, 3n) + 2n * choose(B, 2n) + choose(A, 2n) + A * B +
    10n * A + 11n * B + c + 14n + BigInt(b === 5n) + BigInt(d === 5n) +
    BigInt(b === 4n) * (7n + d) + BigInt(d === 4n) * (7n + b) +
    2n * BigInt(a === 4n) + 4n * BigInt(c === 4n) + 2n * BigInt(e === 4n);
  assert.equal(polynomial[10], expected10, `q10 at ${leaves}`);
  const twiceK = 2n * (choose(B, 4n) + A * choose(B, 2n) + choose(A, 2n) + 4n * A * B +
    2n * B * B + 2n * choose(B, 3n) + choose(A, 3n) + 13n) + 33n * A + 24n * B + 3n * c +
    5n * s * s + 7n * B * B + 6n * s * B + 10n * s * c + 6n * B * c + 8n * c * c;
  const total = A + B;
  const extra = BigInt(b === 6n) + BigInt(d === 6n) + BigInt(b === 5n) * (8n + d) +
    BigInt(d === 5n) * (8n + b) + 2n * BigInt(a === 5n) + 4n * BigInt(c === 5n) + 2n * BigInt(e === 5n) +
    BigInt(b === 4n) * (choose(4n + d, 2n) + total + A + d + 21n) +
    BigInt(d === 4n) * (choose(4n + b, 2n) + total + A + b + 21n) +
    (total + 10n) * (BigInt(a === 4n) + BigInt(e === 4n)) +
    (2n * total + 16n) * BigInt(c === 4n) + BigInt(b === 4n && d === 4n);
  const orderPart = x * x + (x - y) * (x - y);
  assert.equal(2n * polynomial[11], twiceK + orderPart + 2n * extra, `q11 at ${leaves}`);

  const averageTwice = [s, B, 2n * c, B, s].map(n => Number(n - 6n));
  const distance = distanceForm(leaves.map(n => n - 3));
  const orderVariance = 40n * x * x + 36n * y * y - 24n * x * y;
  assert.equal(BigInt(4 * distance - distanceForm(averageTwice)), 4n * orderVariance);
  return [A, B, c, expected10, polynomial[11], distance].join(",");
}

let minFiveBoundary = 0;
let minSix = 0;
const signatures = new Set();
for (let a = 5; a <= 10; a++) {
  for (let b = 5; b <= 10; b++) {
    for (let c = 5; c <= 10; c++) {
      for (let d = 5; d <= 10; d++) {
        for (let e = 5; e <= 10; e++) {
          if (a > e || (a === e && b > d)) continue;
          const leaves = [a, b, c, d, e];
          const signature = check(leaves);
          if (Math.min(...leaves) === 5) minFiveBoundary++;
          else {
            assert(!signatures.has(signature), `signature collision at ${leaves}`);
            signatures.add(signature);
            minSix++;
          }
        }
      }
    }
  }
}

let minFourBoundary = 0;
for (let a = 4; a <= 8; a++) {
  for (let b = 4; b <= 8; b++) {
    for (let c = 4; c <= 8; c++) {
      for (let d = 4; d <= 8; d++) {
        for (let e = 4; e <= 8; e++) {
          const leaves = [a, b, c, d, e];
          if (Math.min(...leaves) !== 4 || a > e || (a === e && b > d)) continue;
          check(leaves);
          minFourBoundary++;
        }
      }
    }
  }
}

for (const leaves of [[6, 43, 67, 6, 70], [47, 6, 32, 6, 72], [75, 6, 80, 7, 55]]) check(leaves);

const powers = [[1n, 0n], [0n, 1n], [-1n, -1n]];
let oddCases = 0;
for (const length of [1, 3, 5, 7, 9, 11, 13, 15]) {
  for (let seed = 0; seed < 24; seed++) {
    const leaves = Array.from({ length }, (_, i) => 3 + (seed + 3 * i + seed * i + i * i) % 8);
    const A = sum(leaves.filter((_, i) => i % 2 === 0));
    const B = sum(leaves.filter((_, i) => i % 2 === 1));
    const polynomial = specialization(leaves.map(e => e + 1));
    const alternate = spineTwoColors(length, A, B);
    const half = Math.floor(length / 2);
    const lowest = length + half;
    const evenThrees = leaves.filter((e, i) => i % 2 === 1 && e === 3).length;
    assert.equal(polynomial[lowest + 1], BigInt(B + half + 1 + evenThrees));
    const lastJet = Math.min(Math.min(...leaves) - 1, 3);
    for (let degree = 0; degree <= lastJet; degree++) {
      const coefficient = [0n, 0n];
      for (let n = degree; n < polynomial.length; n++) {
        const weight = (polynomial[n] - (alternate[n] ?? 0n)) * choose(BigInt(n), BigInt(degree));
        const root = powers[(n - degree) % 3];
        coefficient[0] += weight * root[0];
        coefficient[1] += weight * root[1];
      }
      assert.deepEqual(coefficient, [0n, 0n]);
    }
    oddCases++;
  }
}

console.log(`${minSix} reflection classes at the six-leaf bound and 3 larger samples checked exactly.`);
console.log(`${minFiveBoundary} additional boundary checks confirmed the five-leaf corrections.`);
console.log(`${minFourBoundary} boundary checks confirmed the four-leaf corrections.`);
console.log(`${oddCases} odd-spine samples verified the lowest coefficient formula and cubic jets.`);
