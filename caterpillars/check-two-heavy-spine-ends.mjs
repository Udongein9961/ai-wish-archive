import assert from "node:assert/strict";

const colors = [0, 1, 2, 3];
const modulus = 1_000_003;
for (let i = 2; i * i <= modulus; i++) assert.notEqual(modulus % i, 0);

function power(base, exponent) {
  let result = 1;
  while (exponent > 0) {
    if (exponent % 2 === 1) result = result * base % modulus;
    base = base * base % modulus;
    exponent = Math.floor(exponent / 2);
  }
  return result;
}

function leafFactors(q) {
  const weights = colors.map(c => power(q, c));
  const sum = weights.reduce((a, b) => a + b);
  return weights.map(weight => (sum - weight) % modulus);
}

function evaluate(leaves, q) {
  const factors = leafFactors(q);
  let states = [0, 0, 0, 0];
  let total = 1;
  for (const amount of leaves) {
    states = colors.map(c => {
      const allowed = (total - states[c] + modulus) % modulus;
      return allowed * power(q, c) % modulus * power(factors[c], amount) % modulus;
    });
    total = states.reduce((a, b) => a + b) % modulus;
  }
  return total;
}

function* compositions(order) {
  if (order === 0) {
    yield [];
    return;
  }
  for (let part = 1; part <= order; part++) {
    for (const rest of compositions(order - part)) yield [part, ...rest];
  }
}

const bound = 9;
const gap = 93 * bound + 3817;
const order = 3 * gap + 40;
const fingerprints = new Set();

function pinnedMatrix(parts, q) {
  const weights = colors.map(c => q ** BigInt(c));
  const sum = weights.reduce((a, b) => a + b);
  const local = (c, part) => weights[c] * (sum - weights[c]) ** BigInt(part - 1);
  return colors.map(first => {
    let row = colors.map(c => c === first ? local(c, parts[0]) : 0n);
    for (const part of parts.slice(1)) {
      const total = row.reduce((a, b) => a + b);
      row = colors.map(c => local(c, part) * (total - row[c]));
    }
    return row;
  });
}

let matrices = 0;
for (let n = 0; n <= bound; n++) {
  const seenMatrices = new Set();
  for (const parts of compositions(n)) {
    if (n > 0) {
      const h = parts.length;
      const atOne = pinnedMatrix(parts, 1n);
      assert.equal(atOne[0][0] - atOne[0][1], (-1n) ** BigInt(h - 1) * 3n ** BigInt(n - h));

      // Every coefficient is smaller than the total proper coloring count bound.
      // Packing at a larger base makes this an exact polynomial comparison.
      const base = 2n ** BigInt(2 * n + 2);
      assert(base > 4n * 3n ** BigInt(n - 1));
      const key = pinnedMatrix(parts, base).flat().join(",");
      assert(!seenMatrices.has(key), `pinned collision at ${parts}`);
      seenMatrices.add(key);
      matrices++;
    }

    for (let light = gap; light <= gap + 6; light++) {
      const heavy = order - n - 2 - light;
      assert(heavy - light >= gap);
      const leaves = [heavy, ...parts.map(part => part - 1), light];
      const key = [2, 11, 23, 37].map(q => evaluate(leaves, q)).join(",");
      assert(!fingerprints.has(key), `ordinary P4 collision in fingerprints at ${leaves}`);
      fingerprints.add(key);
    }
  }
}

const leafValuations = [[1, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1], [0, 1, 0, 0]];
const factorDegrees = [1, 2, 3, 3];

function expectedDimension(cap, first, second) {
  const total = 3 * cap + 1;
  let rank = 0;
  for (const i of colors) {
    for (const j of colors) {
      const delta = factorDegrees.map((degree, k) => degree * (
        leafValuations[i][k] * (first[0] - second[0]) +
        leafValuations[j][k] * (first[1] - second[1])
      ));
      const positive = delta.reduce((sum, d) => sum + Math.max(0, d), 0);
      const negative = delta.reduce((sum, d) => sum + Math.max(0, -d), 0);
      rank += 2 * total - Math.max(0, total - Math.max(positive, negative));
    }
  }
  return rank;
}

function evaluationRow(cap, first, second, q) {
  const factors = leafFactors(q);
  const row = [];
  for (const [heavy, light] of [first, second]) {
    const heavyWeights = factors.map(factor => power(factor, heavy));
    const lightWeights = factors.map(factor => power(factor, light));
    for (const i of colors) {
      for (const j of colors) {
        let value = heavyWeights[i] * lightWeights[j] % modulus * power(q, i + j) % modulus;
        for (let t = 0; t <= 3 * cap; t++) {
          row.push(value);
          value = value * q % modulus;
        }
      }
    }
  }
  return row;
}

function verifyRank(cap, first, second) {
  const expected = expectedDimension(cap, first, second);
  const basis = [];
  for (let q = 1; basis.length < expected && q <= 450; q++) {
    const row = evaluationRow(cap, first, second, q);
    for (const { pivot, values } of basis) {
      const factor = row[pivot];
      if (factor === 0) continue;
      for (let k = pivot; k < row.length; k++) {
        row[k] = (row[k] - factor * values[k] % modulus + modulus) % modulus;
      }
    }
    const pivot = row.findIndex(value => value !== 0);
    if (pivot < 0) continue;
    const inverse = power(row[pivot], modulus - 2);
    for (let k = pivot; k < row.length; k++) row[k] = row[k] * inverse % modulus;
    basis.push({ pivot, values: row });
    basis.sort((a, b) => a.pivot - b.pivot);
  }
  assert.equal(basis.length, expected, `factor separation rank at ${cap}, ${first}, ${second}`);
  return expected;
}

const ranks = [];
for (let cap = 0; cap <= 2; cap++) {
  const light = 93 * cap + 3817;
  const first = [2 * light + 10, light + 3];
  for (const [x, y] of [[0, 0], [1, -1], [1, 0], [4, 3]]) {
    const second = [first[0] + x, first[1] + y];
    ranks.push(verifyRank(cap, first, second));
  }
}

console.log(`Two heavy ends: ${fingerprints.size} distinct ordinary P4 fingerprints at order ${order}.`);
console.log(`Interior: ${matrices} exact pinned matrices, distinct at each order; all spine lengths verified.`);
console.log(`Independent factor-space rank checks: ${ranks.join(", ")}.`);
