import assert from "node:assert/strict";
import { specialization, spineTwoColors } from "./coloring-polynomial.mjs";

const words = Array.from({ length: 256 }, (_, n) =>
  Array.from({ length: 4 }, (_, i) => (n >> (2 * i)) & 3)).filter(
  word => word.slice(1).every((color, i) => color !== word[i]));
const chooseTwo = n => n * (n - 1) / 2;
const chooseThree = n => n * (n - 1) * (n - 2) / 6;

function low(leaves) {
  const coefficients = [0, 0, 0, 0];
  for (const word of words) {
    let degree = 0;
    let linear = 0;
    let quadratic = 0;
    let cubic = 0;
    let overlap = 0;
    for (let i = 0; i < 4; i++) {
      const color = word[i];
      const e = leaves[i];
      degree += color === 0 ? e : color;
      if (color !== 1) linear += e;
      if (color !== 2) quadratic += e;
      if (color === 1 || color === 2) cubic += e;
      else overlap += e;
    }
    if (degree > 7) continue;
    const term = [1, linear, chooseTwo(linear) + quadratic,
      chooseThree(linear) + linear * quadratic - overlap + cubic];
    for (let k = degree; k <= 7; k++) coefficients[k - 4] += term[k - degree];
  }
  return coefficients;
}

function variance(leaves) {
  const [a, b, c, d] = leaves.map(e => e - 3);
  return 27 * (a * a + b * b + c * c + d * d) - 18 * (a * b + b * c + c * d) +
    6 * (a * c + b * d) - 2 * a * d;
}

function orient(leaves) {
  const [a, b, c, d] = leaves;
  const count = leaves.filter(e => e === 1).length;
  if ((count === 1 && (c === 1 || d === 1)) || (count === 2 && c === 1 && d === 1) ||
      (count === 2 && b === 1 && d === 1) || (count === 3 && (a !== 1 || b !== 1))) {
    return leaves.toReversed();
  }
  return leaves;
}

function correction(a, c, d) {
  return Number(a === 2) * (c + 4) + Number(a === 3) + Number(c === 2) * (a + 9) +
    2 * Number(c === 3) + 7 * Number(d === 3) + Number(d === 4) +
    6 * Number(a === 2 && c === 2) + Number((a === 2 && c === 3) || (a === 3 && c === 2));
}

function verifyStencil(leaves) {
  const [a, b, c, d] = orient(leaves);
  const [j4, j5, j6, j7] = low([a, b, c, d]);
  assert.equal(j4, Number(a === 1 && c === 1) + Number(b === 1 && d === 1));
  if (j4 === 1) {
    if (b !== 1) assert.equal(j5, 7);
    else if (c === 1) assert.equal(j5, 9 + Number(d === 2));
    else assert.equal(j5, 10 + Number(c === 2));
  } else if (j4 === 0) {
    let expected;
    if (a === 1 && b !== 1 && d !== 1) {
      expected = [1 + Number(c === 2), 5 + c + 2 * Number(b === 2) + 7 * Number(c === 2) +
        3 * Number(d === 2) + Number(c === 3) + Number(b === 2 && d === 2)];
    } else if (a !== 1 && b === 1 && c !== 1) {
      expected = [2 + Number(d === 2), 8 + c + d + Number(a === 2) + 2 * Number(c === 2) +
        6 * Number(d === 2) + Number(d === 3) + Number(a === 2 && c === 2)];
      if (d >= 3) {
        const sum = c + d;
        const c0 = correction(a, c, d);
        assert.equal(j7, 19 + 5 * a + (9 * sum + c * c + d * d) / 2 + c0);
        assert.equal(variance([a, 1, c, d]) - 72 * j7,
          27 * a * a - 498 * a - 9 * sum * sum - 2 * a * sum - 438 * sum +
          (8 * a + 24) * c - 837 - 72 * c0);
      }
    } else if (a === 1 && b === 1) {
      expected = [3 + Number(c === 2) + Number(d === 2), 11 + 2 * c + d +
        7 * Number(c === 2) + 8 * Number(d === 2) + Number(c === 3) + Number(d === 3)];
    } else if (b === 1 && c === 1) {
      expected = [4 + Number(a === 2) + Number(d === 2), 16 + a + d +
        6 * Number(a === 2) + 6 * Number(d === 2) + Number(a === 3) + Number(d === 3)];
    } else {
      assert(a === 1 && d === 1);
      expected = [4 + Number(b === 2) + Number(c === 2), 14 + 2 * b + 2 * c +
        7 * Number(b === 2) + 7 * Number(c === 2) + Number(b === 3) + Number(c === 3)];
    }
    assert.deepEqual([j5, j6], expected);
  }
}

let stencils = 0;
for (let a = 1; a <= 8; a++) {
  for (let b = 1; b <= 8; b++) {
    for (let c = 1; c <= 8; c++) {
      for (let d = 1; d <= 8; d++) {
        if (Math.min(a, b, c, d) !== 1) continue;
        verifyStencil([a, b, c, d]);
        stencils++;
      }
    }
  }
}

const add = ([a, b], [c, d]) => [a + c, b + d];
const scale = ([a, b], factor) => [a * factor, b * factor];
const multiply = ([a, b], [c, d]) => [a * c - b * d, a * d + b * c - b * d];
const rootPowers = [[1n, 0n], [0n, 1n], [-1n, -1n]];
const phases = [[1n, 0n], [1n, 1n], [0n, 1n], [-1n, 0n], [-1n, -1n], [0n, -1n]];
const localA = [1n, -1n];

let endpointJets = 0;
for (let b = 2; b <= 10; b++) {
  for (let c = 2; c <= 10; c++) {
    for (let d = 2; d <= 10; d++) {
      const odd = 1 + c;
      const even = b + d;
      const leaves = [1, b, c, d];
      const polynomial = specialization(leaves.map(e => e + 1));
      const alternate = spineTwoColors(4, odd, even);
      let derivative = [0n, 0n];
      for (let k = 1; k < polynomial.length; k++) {
        derivative = add(derivative, scale(rootPowers[(k - 1) % 3],
          BigInt(k) * (polynomial[k] - (alternate[k] ?? 0n))));
      }
      let expected = multiply(rootPowers[2], add(phases[odd % 6], scale(phases[even % 6], -1n)));
      for (let copy = 0; copy < odd + even; copy++) expected = multiply(expected, localA);
      assert.deepEqual(derivative, expected);
      assert.deepEqual(low(leaves).map(BigInt), polynomial.slice(4, 8));
      endpointJets++;
    }
  }
}

function compare(first, second) {
  const left = low(first);
  const right = low(second);
  assert.equal(first.reduce((a, b) => a + b), second.reduce((a, b) => a + b));
  assert.deepEqual(left.slice(0, 3), right.slice(0, 3));
  assert.notDeepEqual([variance(first), left[3]], [variance(second), right[3]], `${first} vs ${second}`);
}

const finite = [0, 0, 0, 0, 0];
for (const a of [6, 15, 24]) {
  const k = (a + 3) / 9;
  for (let c = 3; c <= 13; c++) {
    for (let d = 4; d <= 13; d++) {
      const rightC = d - k;
      const rightD = c + k;
      if (rightC === c || rightC < 3 || rightC > 13 || rightD < 4 || rightD > 13) continue;
      compare([a, 1, c, d], [a, 1, rightC, rightD]);
      finite[0]++;
    }
  }
}
for (let a = 3; a <= 21; a++) {
  for (let sum = 7; a + sum <= 28; sum++) {
    for (let c = 3; c <= sum - 4; c++) {
      compare([a, 1, c, sum - c], [a + 1, 1, sum - 4, 3]);
      finite[1]++;
    }
  }
}
for (let a = 3; a <= 15; a++) {
  for (let sum = 8; a + sum <= 23; sum++) {
    compare([a, 1, 3, sum - 3], [a + 2, 1, 2, sum - 4]);
    finite[2]++;
  }
}
for (let sum = 7; sum <= 39; sum++) {
  for (let c = 3; c <= sum - 4; c++) {
    compare([2, 1, c, sum - c], [3, 1, 2, sum - 3]);
    finite[3]++;
  }
}
compare([2, 1, 3, 4], [4, 1, 2, 3]);
compare([2, 1, 3, 3], [3, 1, 2, 3]);
finite[4] += 2;

let classes = 0;
let fullComparisons = 0;
const seen = new Map();
for (let a = 1; a <= 26; a++) {
  for (let b = 1; b <= 26; b++) {
    for (let c = 1; c <= 26; c++) {
      for (let d = 1; d <= 26; d++) {
        if (Math.min(a, b, c, d) !== 1 || a > d || (a === d && b > c)) continue;
        const leaves = [a, b, c, d];
        const key = [a + b + c + d, ...low(leaves), variance(leaves)].join(",");
        const earlier = seen.get(key);
        if (earlier) {
          const previous = specialization(earlier.map(e => e + 1));
          const current = specialization(leaves.map(e => e + 1));
          assert.notDeepEqual(previous, current);
          fullComparisons++;
        } else seen.set(key, leaves);
        classes++;
      }
    }
  }
}

console.log(`${stencils} stencil checks and ${endpointJets} cubic endpoint jets.`);
console.log(`Proof-reduced finite comparisons: ${finite.join(", ")}.`);
console.log(`${classes} reflection classes with minimum 1, ${fullComparisons} full comparisons of low signature ties.`);
