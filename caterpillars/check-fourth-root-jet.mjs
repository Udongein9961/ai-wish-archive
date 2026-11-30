import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';

const z = (exponent) => (-3n) ** BigInt(exponent);
const abs = n => n < 0n ? -n : n;

// Return the pairs-only second jet scaled by (-3)^(number of residue-zero edges).
function scaledPairJet(parts) {
  let residue = 0;
  const edges = parts.slice(0, -1).map(part => {
    residue = (residue + part) % 4;
    return residue;
  });
  const counts = [0, 0, 0, 0];
  for (const edge of edges) counts[edge]++;
  let value = 0n;
  for (let i = 0; i < parts.length; i++) {
    const interval = [0, 0, 0, 0];
    const a = BigInt(parts[i]);
    for (let j = i + 1; j < parts.length; j++) {
      interval[edges[j - 1]]++;
      const b = BigInt(parts[j]);
      const power = s => z(counts[0] - interval[0] + interval[s]);
      value += -2n * (3n * a - 4n) * b * power(1) + a * b * power(2)
        - 2n * a * (3n * b - 4n) * power(3);
    }
  }
  return { value, counts };
}

// Independently evaluate moments of the actual enumerated color-sum polynomial.
function compareLiteral(parts) {
  const order = parts.reduce((total, a) => total + a, 0);
  assert.equal(order % 4, 0);
  const center = [0n, 0n, 0n, 0n], first = center.slice(), second = center.slice();
  for (const [degree, count] of specialization(parts).entries()) {
    const m = BigInt(2 * degree - 3 * order);
    center[degree % 4] += count;
    first[degree % 4] += m * count;
    second[degree % 4] += m ** 2n * count;
  }
  assert.equal(center[1] - center[3], 0n);
  assert.equal(first[0] - first[2], 0n);
  assert.equal(first[1] - first[3], 0n);
  assert.equal(second[1] - second[3], 0n);
  const actual = center[0] - center[2];
  const { value, counts } = scaledPairJet(parts);
  assert.equal(actual, BigInt((-1) ** (order - 1)) * 4n * z(counts[0]));
  const diagonal = parts.reduce((sum, a) => sum + BigInt(32 * a - 11 * a * a - 16), 0n);
  assert.equal(z(counts[0]) * (second[0] - second[2] - actual * diagonal), 2n * actual * value);
}

let literalChecks = 0;
for (let code = 0; code < 4 ** 5; code++) {
  const parts = Array.from({ length: 5 }, (_, i) => 2 + Math.floor(code / 4 ** i) % 4);
  if (parts.reduce((a, b) => a + b) % 4 !== 0) continue;
  compareLiteral(parts);
  literalChecks++;
}

function markedParts(gaps, L, R, r) {
  const marks = new Set([L]);
  let point = L;
  for (const gap of gaps) { point += gap; marks.add(point); }
  return Array.from({ length: point + R + 1 }, (_, i) => marks.has(i) ? r : 4);
}

function valuation(nonzero) {
  assert.notEqual(nonzero, 0n);
  let count = 0;
  while (nonzero % 3n === 0n) { nonzero /= 3n; count++; }
  return count;
}

const markedExamples = [
  [1, 3, 1, 1, 4, 1, 2], [1, 1, 1, 1, 3, 3, 3],
  [1, 1, 5, 1, 5, 2, 5], [1, 1, 3, 1, 4, 2, 8],
  [1, 5, 7, 2, 3, 1, 5], [1, 5, 1, 2, 9, 4, 5],
];
let residueChecks = 0, recovered = 0, zeroMarginChecks = 0;
for (const gaps of markedExamples) for (const r of [3, 5, 7, 9]) {
  const N1 = gaps[0] + gaps[4], N2 = gaps[1] + gaps[5], N3 = gaps[2] + gaps[6];
  const o = N1 + N3;
  const oddPart = BigInt(r);
  const d = oddPart - 4n;
  const kappa = r % 4 === 1 ? oddPart : 1n;
  const u = 1n + 2n * d;
  const a = BigInt(gaps[2]), b = BigInt(gaps[4]);
  const zeroMargins = scaledPairJet(markedParts(gaps, 0, 0, r)).value;
  assert.equal((zeroMargins - (a + u) * (b + u) + kappa * (BigInt(N2) + a + b + 2n)) % 3n, 0n);
  zeroMarginChecks++;
  for (const [L, R] of [[1, 2], [2, 4], [Math.floor(o / 2), Math.floor(o / 2) + 1], [o + 2, o + 4]]) {
    const parts = markedParts(gaps, L, R, r);
    const { value, counts } = scaledPairJet(parts);
    assert.equal(counts[0], L + R + gaps[3]);
    assert.equal(counts[2], N2);
    assert.deepEqual([counts[1], counts[3]].sort((a, b) => a - b), [N1, N3].sort((a, b) => a - b));
    const common = 16n * ((1n - z(L)) / 4n) * ((1n - z(R)) / 4n);
    const m = Math.min(L, R), modulus = abs(z(m));
    const residual = value - common * z(N2);
    assert.equal((residual + 4n * common * (z(N1) + z(N3))) % modulus, 0n);
    const residue = residual % modulus;
    if (residue !== 0n) {
      assert.equal(valuation(residue), Math.min(N1, N3));
      recovered++;
    } else if (m >= Math.floor(o / 2)) {
      assert.equal(Math.floor(o / 2), Math.min(N1, N3));
      recovered++;
    }
    residueChecks++;
  }
  compareLiteral(markedParts(gaps, 1, 2, r));
  literalChecks++;
}

console.log({ literalChecks, residueChecks, recovered, zeroMarginChecks });
