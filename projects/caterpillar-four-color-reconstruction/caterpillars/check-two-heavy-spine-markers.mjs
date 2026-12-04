import assert from "node:assert/strict";
import { specializationByLastColor } from "./coloring-polynomial.mjs";

const colors = [0, 1, 2, 3];

function* branches(order) {
  if (order === 0) {
    yield [];
  } else if (order > 1) {
    yield [order - 1];
    for (let part = 1; part <= order - 2; part++) {
      for (const tail of branches(order - part)) yield [part - 1, ...tail];
    }
  }
}

function gcd(a, b) {
  while (b !== 0n) [a, b] = [b, a % b];
  return a < 0n ? -a : a;
}

const projective = new Set();
const packedBase = 2n ** 52n;
for (let order = 1; order <= 12; order++) {
  const candidates = order === 1 ? [[0]] : branches(order);
  for (const leaves of candidates) {
    const parts = leaves.toReversed().map(count => count + 1);
    const vector = specializationByLastColor(parts).map(poly => poly.reduceRight(
      (value, coefficient) => value * packedBase + coefficient, 0n
    ));
    const divisor = vector.reduce(gcd);
    const key = vector.map(value => value / divisor).join(",");
    assert(!projective.has(key), `projective equality at packed point for ${leaves}`);
    projective.add(key);
  }
}

function* palindromes(length) {
  if (length === 0) yield [];
  else if (length === 1) {
    for (const digit of [0, 1, 2]) yield [digit];
  } else {
    for (const middle of palindromes(length - 2)) {
      for (const digit of [0, 1, 2]) yield [digit, ...middle, digit];
    }
  }
}

function addJets(a, b) {
  return [a[0] + b[0], a[1] + b[1]];
}

function jetMatrix(middle) {
  return colors.map(forbidden => {
    let jets = colors.map(c => c === forbidden ? [1n, 0n] : [0n, 0n]);
    for (const amount of middle) {
      jets = colors.map(c => {
        const [value, derivative] = jets.filter((_, i) => i !== c).reduce(addJets);
        const base = 3n ** BigInt(amount);
        const localDerivative = BigInt(c) * base + (amount === 0 ? 0n :
          BigInt((6 - c) * amount) * 3n ** BigInt(amount - 1));
        return [value * base, derivative * base + value * localDerivative];
      });
    }
    return colors.map(forbidden => jets.filter((_, i) => i !== forbidden).reduce(addJets));
  });
}

function crossRatioJet(middle) {
  const matrix = jetMatrix(middle);
  const [a, da] = matrix[0][0];
  const [b, db] = matrix[1][1];
  const [c, dc] = matrix[0][1];
  const [d, dd] = matrix[1][0];
  const denominator = a * b * c * d;
  const numerator = da * b * c * d + a * db * c * d - a * b * dc * d - a * b * c * dd;

  const length = BigInt(middle.length + 1);
  const power = (-3n) ** length;
  const valueNum = (power + 3n) ** 2n;
  const valueDen = (power - 1n) ** 2n;
  assert.equal(a * b * valueDen, c * d * valueNum);
  let derivativeNum = 0n;
  for (let k = 1n; k < length; k++) {
    derivativeNum += 8n * BigInt(3 - middle[Number(k - 1n)]) *
      ((-3n) ** k + (-3n) ** (length - k) - power - 1n);
  }
  const derivativeDen = 3n * (power + 3n) * (power - 1n);
  assert.equal(numerator * derivativeDen, denominator * derivativeNum);
  const common = gcd(numerator, denominator);
  return `${numerator / common},${denominator / common}`;
}

let exactJetCases = 0;
for (let length = 1; length <= 12; length++) {
  const seen = new Set();
  const candidates = length === 1 ? Array.from({ length: 201 }, (_, i) => [i]) : palindromes(length);
  for (const middle of candidates) {
    const key = crossRatioJet(middle);
    assert(!seen.has(key), `cross-ratio collisions at ${middle}`);
    seen.add(key);
    exactJetCases++;
  }
}

function twoMiddleZeroJets(a, b) {
  return colors.map(i => colors.map(j => {
    const coefficients = Array(7).fill(0);
    for (const r of colors) {
      for (const s of colors) {
        if (r === i || s === j || r === s) continue;
        const degree = (r === 0 ? a : r) + (s === 0 ? b : s);
        if (degree > 5) continue;
        coefficients[degree]++;
        coefficients[degree + 1] += (r === 1 ? 0 : a) + (s === 1 ? 0 : b);
      }
    }
    const degree = coefficients.findIndex(value => value > 0);
    return [degree, coefficients[degree], coefficients[degree + 1]];
  }));
}

function clippedSignature(jets) {
  return [[1, 2], [2, 1]].map(([i, j]) => {
    const [left, right, bottom, top] = [jets[i][j], jets[0][0], jets[i][0], jets[0][j]];
    return [left[0] + right[0] - bottom[0] - top[0], left[1] * right[1] / (bottom[1] * top[1])].join(",");
  }).join(";");
}

const clippedTable = [
  ["2,2;2,2", "1,2;2,4", "0,1;1,1", "0,2;1,2"],
  ["2,4;1,2", "1,2;1,2", "0,1;1,3", "0,2;1,4"],
  ["1,1;0,1", "1,3;0,1", "0,1;0,1", "0,2;0,1"],
  ["1,2;0,2", "1,4;0,2", "0,1;0,2", "0,2;0,2"],
];
assert.equal(new Set(clippedTable.flat()).size, 16);
const orderedPairs = new Set();
for (let a = 0; a <= 35; a++) {
  for (let b = 0; b <= 35; b++) {
    const jets = twoMiddleZeroJets(a, b);
    const signature = clippedSignature(jets);
    assert.equal(signature, clippedTable[Math.min(a, 3)][Math.min(b, 3)]);
    let key = `${crossRatioJet([a, b])},${signature}`;
    if (a >= 3 && b >= 3) {
      const numerator = [jets[1][2], jets[2][3], jets[3][1]];
      const denominator = [jets[2][1], jets[3][2], jets[1][3]];
      for (const [degree, leading] of [...numerator, ...denominator]) {
        assert.equal(degree, 3);
        assert.equal(leading, 1);
      }
      const linear = numerator.reduce((total, x) => total + x[2], 0) -
        denominator.reduce((total, x) => total + x[2], 0);
      assert.equal(linear, b - a);
      key += `,${linear}`;
    }
    assert(!orderedPairs.has(key));
    orderedPairs.add(key);
  }
}

const modulus = 1_000_003;

function modularPower(q, count) {
  let value = 1;
  while (count !== 0) {
    if (count % 2 === 1) value = value * q % modulus;
    q = q * q % modulus;
    count = Math.floor(count / 2);
  }
  return value;
}

function evaluate(leaves, q) {
  const monomials = colors.map(c => modularPower(q, c));
  const sum = monomials.reduce((a, b) => a + b);
  const leafFactors = monomials.map(weight => (sum - weight) % modulus);
  let vector = [0, 0, 0, 0];
  let total = 1;
  for (const count of leaves) {
    vector = colors.map(c => (total + modulus - vector[c]) * monomials[c] % modulus *
      modularPower(leafFactors[c], count) % modulus);
    total = vector.reduce((a, b) => a + b) % modulus;
  }
  return total;
}

const bound = 8;
const gap = 93 * bound + 3817;
const order = 3 * gap + 22;
const middles = [[], ...Array.from({ length: bound }, (_, i) => [i])];
for (let a = 0; a <= bound - 2; a++) {
  for (let b = 0; a + b <= bound - 2; b++) middles.push([a, b]);
}
for (let length = 3; length <= bound; length++) {
  for (const middle of palindromes(length)) {
    if (length + middle.reduce((a, b) => a + b, 0) <= bound) middles.push(middle);
  }
}

const fullFingerprints = new Set();
for (const middle of middles) {
  const middleOrder = middle.length + middle.reduce((a, b) => a + b, 0);
  for (let outer = 0; outer <= bound - middleOrder; outer++) {
    for (let leftOrder = 0; leftOrder <= outer; leftOrder++) {
      for (const left of branches(leftOrder)) {
        for (const right of branches(outer - leftOrder)) {
          for (let light = gap; light <= gap + 4; light++) {
            const heavy = order - outer - middleOrder - 2 - light;
            assert(heavy - light >= gap);
            const leaves = [...left.toReversed(), heavy, ...middle, light, ...right];
            const key = [2, 11, 23, 37].map(q => evaluate(leaves, q)).join(",");
            assert(!fullFingerprints.has(key), `full P4 fingerprints matched at ${leaves}`);
            fullFingerprints.add(key);
          }
        }
      }
    }
  }
}

console.log(`${projective.size} rooted vectors distinguished projectively at an integer point.`);
console.log(`${exactJetCases} exact middle cross-ratio jets, all distinct for each fixed length.`);
console.log(`${orderedPairs.size} exact signatures distinguished ordered pairs of middle leaf counts.`);
console.log(`${fullFingerprints.size} distinct ordinary P4 fingerprints at order ${order}.`);
