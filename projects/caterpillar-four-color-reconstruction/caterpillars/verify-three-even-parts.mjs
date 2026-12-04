import assert from 'node:assert/strict';

function add(a, b) {
  return a.map((x, i) => x + b[i]);
}

function multiply(a, b) {
  return [a[0] * b[0], a[1] * b[0] + a[0] * b[1],
    a[2] * b[0] + 2n * a[1] * b[1] + a[0] * b[2]];
}

// Each state records a polynomial's value and its first two derivatives at q.
// Process actual vertices, including individual leaves.
function coloringDerivatives(parts, q) {
  const parent = parts.map((_, i) => i - 1);
  parts.forEach((part, i) => {
    for (let leaf = 1; leaf < part; leaf++) parent.push(i);
  });
  const monomials = Array.from({ length: 4 }, (_, c) => {
    const color = BigInt(c);
    return [q ** color, c > 0 ? color * q ** (color - 1n) : 0n,
      c > 1 ? color * (color - 1n) * q ** (color - 2n) : 0n];
  });
  const states = parent.map(() => [...monomials]);
  for (let i = parent.length - 1; i > 0; i--) {
    for (let color = 0; color < 4; color++) {
      let choices = [0n, 0n, 0n];
      for (let childColor = 0; childColor < 4; childColor++) {
        if (color !== childColor) choices = add(choices, states[i][childColor]);
      }
      const p = parent[i];
      states[p][color] = multiply(states[p][color], choices);
    }
  }
  return states[0].reduce(add, [0n, 0n, 0n]);
}

// Clear the common denominator 3^(length-1) in T and L.
function pairStatistics(parts) {
  const scale = 3n ** BigInt(parts.length - 1);
  let T = 0n, L = 0n;
  for (let i = 0; i < parts.length; i++) {
    const a = BigInt(parts[i]);
    T += a * a * scale;
    for (let j = i + 1; j < parts.length; j++) {
      const b = BigInt(parts[j]);
      const power = j - i;
      const weight = (-1n) ** BigInt(power) * 3n ** BigInt(parts.length - 1 - power);
      T += 2n * a * b * weight;
      L += (a + b) * weight;
    }
  }
  return [T, L, scale];
}

const palettes = [[2, 4, 6], [4, 8, 12], [2, 8, 14]];
let words = 0;
let derivativeChecks = 0;
for (const palette of palettes) {
  for (let length = 1; length <= 7; length++) {
    const references = new Map();
    const signatures = new Map();
    for (let code = 0; code < 3 ** length; code++) {
      const parts = Array.from({ length }, (_, i) => palette[Math.floor(code / 3 ** i) % 3]);
      const n = parts.reduce((a, b) => a + b);
      const positive = coloringDerivatives(parts, 1n);
      const negative = coloringDerivatives(parts, -1n);
      const [T, L, scale] = pairStatistics(parts);
      assert.equal(negative[0], 4n * (-1n) ** BigInt(length) * scale);
      const v = [positive[2], negative[2], T, L];
      const reference = references.get(n);
      if (reference) {
        const [dPos, dNeg, dT, dL] = v.map((x, i) => x - reference[i]);
        assert.equal(36n * scale * dPos, 5n * positive[0] * (dT - 8n * dL));
        assert.equal(4n * scale * dNeg, negative[0] * (13n * dT - 24n * dL));
        derivativeChecks += 2;
      } else {
        references.set(n, v);
      }
      const key = [n, positive[2], negative[2]].join(',');
      const word = parts.join(',');
      const reverse = parts.toReversed().join(',');
      const previous = signatures.get(key);
      assert(previous === undefined || previous === word || previous === reverse);
      signatures.set(key, word);
      words++;
    }
  }
}

const a = [8, 6, 2, 2];
const b = [8, 4, 4, 2];
assert.deepEqual(pairStatistics(a), pairStatistics(b));
assert.deepEqual(coloringDerivatives(a, 1n), coloringDerivatives(b, 1n));
assert.deepEqual(coloringDerivatives(a, -1n), coloringDerivatives(b, -1n));
const valueA = coloringDerivatives(a, 2n)[0], valueB = coloringDerivatives(b, 2n)[0];
assert.notEqual(valueA, valueB);
console.log(JSON.stringify({ palettes, maxSpine: 7, words, derivativeChecks,
  fourPartValuesAtTwo: [valueA.toString(), valueB.toString()] }));
