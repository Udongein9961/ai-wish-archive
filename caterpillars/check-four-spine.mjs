import assert from 'node:assert/strict';
import { specialization, spineTwoColors } from './coloring-polynomial.mjs';

const allowedLeaves = [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]];

function smallCoefficients(leaves, limit, allowZero = true) {
  const colors = allowZero ? [0, 1, 2, 3] : [1, 2, 3];
  let states;
  for (const count of leaves) {
    const previous = states;
    states = colors.map((color) => {
      let row = Array(limit + 1).fill(0n);
      if (previous) {
        for (const [i, other] of colors.entries()) {
          if (other === color) continue;
          for (let j = color; j <= limit; j++) row[j] += previous[i][j - color];
        }
      } else {
        row[color] = 1n;
      }
      for (let leaf = 0; leaf < count; leaf++) {
        const next = Array(limit + 1).fill(0n);
        for (const shift of allowedLeaves[color]) {
          for (let i = shift; i <= limit; i++) next[i] += row[i - shift];
        }
        row = next;
      }
      return row;
    });
  }
  return Array.from({ length: limit + 1 }, (_, i) =>
    states.reduce((sum, row) => sum + row[i], 0n));
}

function variance(leaves) {
  const kernel = [27n, -9n, 3n, -1n];
  return leaves.reduce((sum, a, i) =>
    sum + leaves.reduce((row, b, j) => row + BigInt(a * b) * kernel[Math.abs(i - j)], 0n), 0n);
}

function weightedCount(leaves, count) {
  return BigInt(leaves.reduce((weight, value, i) =>
    weight + (value === count ? [1, 2, 2, 1][i] : 0), 0));
}

function cyclotomicOrder(leaves) {
  const odd = leaves[0] + leaves[2];
  const even = leaves[1] + leaves[3];
  const full = specialization(leaves.map((e) => e + 1));
  const base = spineTwoColors(4, odd, even);
  let remainder = full.map((coefficient, i) => coefficient - (base[i] ?? 0n));
  let order = 0;
  while (remainder.length >= 3) {
    const quotient = Array(remainder.length - 2).fill(0n);
    for (let i = remainder.length - 1; i >= 2; i--) {
      quotient[i - 2] = remainder[i];
      remainder[i - 1] -= remainder[i];
      remainder[i - 2] -= remainder[i];
    }
    if (remainder[0] !== 0n || remainder[1] !== 0n) break;
    order++;
    remainder = quotient;
  }
  return order;
}

let tested = 0;
let rivalPairs = 0;
let tiedAtTen = 0;
const candidateBuckets = new Map();
let differentEndSums = 0;
for (let a = 4; a <= 15; a++) {
  for (let b = 4; b <= 15; b++) {
    for (let c = 4; c <= 15; c++) {
      for (let d = 4; d <= 15; d++) {
        const leaves = [a, b, c, d];
        const A = a + c;
        const B = b + d;
        const S = a + d;
        const Q = spineTwoColors(4, A, B);
        const row = smallCoefficients(leaves, 10);
        const positive = smallCoefficients(leaves, 10, false);
        assert.equal(positive[7] - Q[7], 6n);
        assert.equal(row[8] - Q[8], BigInt(8 + 4 * (A + B) - 2 * S) + weightedCount(leaves, 4));
        assert.equal(positive[9] - Q[9],
          BigInt(2 * (A * A + A * B + B * B) - 2 * (A + B) * S + 7 * (A + B) + S * S + 3 * S + 6));
        if (leaves.every((e) => e >= 5)) {
          assert.equal(row[9] - positive[9], weightedCount(leaves, 5));
        }
        if (leaves.every((e) => e >= 6)) {
          assert.equal(row[10] - positive[10], weightedCount(leaves, 6));
        }
        tested++;
        const centered = variance(leaves.map((e) => e - 3));
        const key = `${Math.min(A, B)}:${Math.max(A, B)}:${row[8]}:${centered}`;
        const previous = candidateBuckets.get(key) ?? [];
        for (const item of previous) {
          if (item.S === S) continue;
          const rivalRow = smallCoefficients(item.leaves, 10);
          assert(row[9] !== rivalRow[9] || row[10] !== rivalRow[10] ||
            cyclotomicOrder(leaves) !== cyclotomicOrder(item.leaves));
          differentEndSums++;
        }
        previous.push({ S, leaves });
        candidateBuckets.set(key, previous);
        const k = (A - B) / 5;
        if (!Number.isInteger(k) || k < 1) continue;
        const y = S + 3 * k - a;
        const rival = [y, y + B - S, A - y, S - y];
        if (y <= a || rival.some((e) => e < 4)) continue;
        rivalPairs++;
        assert.equal(variance(leaves), variance(rival));
        const rivalPositive = smallCoefficients(rival, 10, false);
        assert.equal(positive[10] - rivalPositive[10], BigInt(k * (y - a)));
        const rivalRow = smallCoefficients(rival, 10);
        if (row[8] !== rivalRow[8] || row[9] !== rivalRow[9] || row[10] !== rivalRow[10]) continue;
        assert.deepEqual(leaves, [9, B - 7, B - 4, 7]);
        assert.deepEqual(rival, [10, B - 6, B - 5, 6]);
        assert(cyclotomicOrder(leaves) >= 7);
        assert.equal(cyclotomicOrder(rival), 6);
        tiedAtTen++;
      }
    }
  }
}

let shiftedChecks = 0;
const chooseTwo = (n) => n * (n - 1) / 2;
for (let a = 5; a <= 12; a++) {
  for (let b = 5; b <= 12; b++) {
    for (let h = 2; h <= 8; h++) {
      for (let d = h + 4; d <= h + 10; d++) {
        const x = [a, b, h + 4, d];
        const y = [a + h, b + h - 1, 4, d + 1 - h];
        const cx = smallCoefficients(x, 10);
        const cy = smallCoefficients(y, 10);
        assert.equal(cy[9] - cx[9],
          BigInt(a - b + 7) + weightedCount(y, 5) - weightedCount(x, 5));
        if (b >= 6 && d >= h + 6) {
          const expected = (a*a + 4*a*h + 11*a - b*b + 2*b*h - b -
            2*d*h + 8*d + 2*h*h - 14*h + 78) / 2;
          const correction = (a === 5 ? BigInt(h + 11) : 0n) + weightedCount(x, 6);
          assert.equal(cy[10] - cx[10], BigInt(expected) - correction);
          const yp = smallCoefficients(y, 10, false);
          assert.equal(cy[10] - yp[10], BigInt(3 * (y[0] + y[1]) + 4 * y[3] + 30 +
            chooseTwo(y[0] + 4) + chooseTwo(y[1] + 4)));
        }
        shiftedChecks++;
      }
    }
  }
}

for (let B = 14; B < 78; B++) {
  const leaves = [9, B - 7, B - 4, 7];
  const rival = [10, B - 6, B - 5, 6];
  assert.deepEqual(smallCoefficients(leaves, 10), smallCoefficients(rival, 10));
  assert(cyclotomicOrder(leaves) >= 7);
  assert.equal(cyclotomicOrder(rival), 6);
}

console.log({ tested, rivalPairs, tiedAtTen, differentEndSums, shiftedChecks, additionalCyclotomicChecks: 64 });
