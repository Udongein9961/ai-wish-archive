import assert from 'node:assert/strict';
import { statistics } from './coloring-weight-taylor.mjs';

function distanceSums(parts) {
  let quadratic = 0n;
  let linear = 0n;
  const scale = 3n ** BigInt(parts.length - 1);
  for (let i = 0; i < parts.length; i++) {
    for (let j = i + 1; j < parts.length; j++) {
      const factor = scale / (-3n) ** BigInt(j - i);
      quadratic += BigInt(parts[i] * parts[j]) * factor;
      linear += BigInt(parts[i] + parts[j]) * factor;
    }
  }
  return { quadratic, linear, scale };
}

let checked = 0;
for (const [a, b] of [[2, 4], [2, 8], [4, 6], [6, 12]]) {
  for (let length = 1; length <= 10; length++) {
    const constants = new Map();
    const seen = new Map();
    for (let word = 0; word < 2 ** length; word++) {
      const parts = Array.from({ length }, (_, i) => word & 2 ** i ? b : a);
      const n = parts.reduce((sum, p) => sum + p, 0);
      const { taylor: positive } = statistics(parts, 1n);
      const { taylor: negative } = statistics(parts, -1n);
      assert.equal(positive[0], 4n * 3n ** BigInt(n - 1));
      assert.equal(negative[0], -4n * (-3n) ** BigInt(length - 1));
      const { quadratic, linear, scale } = distanceSums(parts);
      const fromPositive = 36n * scale * positive[2] - 5n * positive[0] * (quadratic - 4n * linear);
      const fromNegative = 4n * scale * negative[2] - negative[0] * (13n * quadratic - 12n * linear);
      const pair = [fromPositive, fromNegative];
      assert.deepEqual(pair, constants.get(n) ?? pair);
      constants.set(n, pair);
      const signature = [n, positive[2], negative[2]].join(',');
      const canonical = [parts.join(','), parts.toReversed().join(',')].sort()[0];
      assert.equal(seen.get(signature) ?? canonical, canonical, 'unexpected derivative collision');
      seen.set(signature, canonical);
      checked++;
    }
  }
}

console.log(`Verified ${checked} binary words and both exact derivative identities.`);
