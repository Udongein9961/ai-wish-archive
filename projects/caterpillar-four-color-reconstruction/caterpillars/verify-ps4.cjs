"use strict";

// A collision of polynomials must share both residues. Any tied residues are
// checked by exact polynomial encoding in a base larger than all coefficients.
const modulus = 33554393;
const radix = 2 ** 25;
const probeValues = [127, 193];

function weights(n, q) {
  const palette = [1, q, q ** 2, q ** 3];
  const total = palette.reduce((a, b) => a + b);
  const result = [[], palette];
  for (let part = 2; part <= n; ++part) {
    result.push(palette.map((x, i) => result[part - 1][i] * (total - x) % modulus));
  }
  return result;
}

function walk(n, record) {
  const [a, b] = probeValues.map((q) => weights(n, q));

  // A composition corresponds bijectively to its cut positions in [2,n-2].
  // Reversal reflects these positions through n/2.
  function extend(size, mask, rev, a0, a1, a2, a3, b0, b1, b2, b3) {
    const as = a0 + a1 + a2 + a3;
    const bs = b0 + b1 + b2 + b3;
    for (let part = 1; part <= n - 2 - size; ++part) {
      const cut = size + part;
      const aw = a[part], bw = b[part];
      extend(cut, mask | (1 << (cut - 2)), rev | (1 << (n - 2 - cut)),
        aw[0] * (as - a0) % modulus, aw[1] * (as - a1) % modulus,
        aw[2] * (as - a2) % modulus, aw[3] * (as - a3) % modulus,
        bw[0] * (bs - b0) % modulus, bw[1] * (bs - b1) % modulus,
        bw[2] * (bs - b2) % modulus, bw[3] * (bs - b3) % modulus);
    }
    if (mask > rev) return;
    const aw = a[n - size], bw = b[n - size];
    // Reduce each product before adding. A sum of four unreduced products
    // could reach 2^53 even though every individual product is below it.
    const va = (aw[0] * (as - a0) % modulus) + (aw[1] * (as - a1) % modulus)
      + (aw[2] * (as - a2) % modulus) + (aw[3] * (as - a3) % modulus);
    const vb = (bw[0] * (bs - b0) % modulus) + (bw[1] * (bs - b1) % modulus)
      + (bw[2] * (bs - b2) % modulus) + (bw[3] * (bs - b3) % modulus);
    record((va % modulus) * radix + vb % modulus, mask);
  }

  const starA = a[n].reduce((x, y) => x + y) % modulus;
  const starB = b[n].reduce((x, y) => x + y) % modulus;
  record(starA * radix + starB, 0);
  for (let first = 2; first <= n - 2; ++first) {
    extend(first, 1 << (first - 2), 1 << (n - 2 - first), ...a[first], ...b[first]);
  }
}

function composition(n, mask) {
  const parts = [];
  let previous = 0;
  for (let cut = 2; cut <= n - 2; ++cut) {
    if (mask & (1 << (cut - 2))) {
      parts.push(cut - previous);
      previous = cut;
    }
  }
  parts.push(n - previous);
  return parts;
}

function exactEncoding(n, parts) {
  const base = 4n * 3n ** BigInt(n - 1) + 1n;
  const palette = [1n, base, base ** 2n, base ** 3n];
  const total = palette.reduce((a, b) => a + b);
  let endpoints = palette.map((x) => x * (total - x) ** BigInt(parts[0] - 1));
  for (const part of parts.slice(1)) {
    const sum = endpoints.reduce((a, b) => a + b);
    endpoints = palette.map((x, i) => x * (total - x) ** BigInt(part - 1) * (sum - endpoints[i]));
  }
  return endpoints.reduce((a, b) => a + b);
}

function check(n) {
  if (!Number.isInteger(n) || n < 4 || n > 33) throw Error("Expected 4 <= n <= 33");
  const start = process.hrtime.bigint();
  const cutPositions = n - 3;
  const number = (2 ** cutPositions + 2 ** Math.ceil(cutPositions / 2)) / 2;
  const signatures = new Float64Array(number);
  let index = 0;
  walk(n, (signature) => { signatures[index++] = signature; });
  if (index !== number) throw Error(`count mismatch: ${index} vs ${number}`);
  signatures.sort();

  const duplicated = new Set();
  for (let i = 1; i < index; ++i) {
    if (signatures[i - 1] === signatures[i]) duplicated.add(signatures[i]);
  }

  const collisions = [];
  const exactBuckets = new Map();
  if (duplicated.size > 0) {
    walk(n, (signature, mask) => {
      if (!duplicated.has(signature)) return;
      const parts = composition(n, mask);
      const exact = exactEncoding(n, parts);
      const previous = exactBuckets.get(exact) ?? [];
      for (const other of previous) collisions.push([other, parts]);
      previous.push(parts);
      exactBuckets.set(exact, previous);
    });
  }

  return {
    n, compositions: number, duplicateResidueBuckets: duplicated.size,
    exactlyCheckedCompositions: [...exactBuckets.values()].flat().length,
    collisions, elapsedSeconds: Number((Number(process.hrtime.bigint() - start) / 1e9).toFixed(3)),
    maxRssKiB: process.resourceUsage().maxRSS,
  };
}

if (require.main === module) {
  const orders = process.argv.length > 2 ? process.argv.slice(2).map(Number) : [26, 27, 28];
  for (const order of orders) console.log(JSON.stringify(check(order)));
}

module.exports = {check, exactEncoding, walk};
