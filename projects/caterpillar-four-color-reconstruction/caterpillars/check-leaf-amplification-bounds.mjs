import assert from "node:assert/strict";

const prime = 1_000_003;
for (let divisor = 2; divisor * divisor <= prime; divisor++) {
  assert.notEqual(prime % divisor, 0);
}
assert(prime * prime < Number.MAX_SAFE_INTEGER);

function power(base, exponent) {
  let value = 1;
  while (exponent > 0) {
    if (exponent % 2 === 1) value = (value * base) % prime;
    base = (base * base) % prime;
    exponent = Math.floor(exponent / 2);
  }
  return value;
}

function* allocations(total, length, prefix = []) {
  if (length === 1) {
    yield [...prefix, total];
    return;
  }
  for (let n = 0; n <= total; n++) yield* allocations(total - n, length - 1, [...prefix, n]);
}

function addRow(basis, row) {
  for (let i = 0; i < row.length; i++) {
    if (row[i] === 0) continue;
    const old = basis.get(i);
    if (!old) {
      const inverse = power(row[i], prime - 2);
      for (let j = i; j < row.length; j++) row[j] = (row[j] * inverse) % prime;
      basis.set(i, row);
      return;
    }
    const scale = row[i];
    for (let j = i; j < row.length; j++) {
      row[j] -= (old[j] * scale) % prime;
      if (row[j] < 0) row[j] += prime;
    }
  }
}

function possibleGroups(k, vertices, sum, lambda) {
  const candidates = [];
  for (const counts of allocations(vertices, k)) {
    const spineExponent = counts.reduce((sum, count, color) => sum + count * color, 0);
    for (const amounts of allocations(sum, k)) {
      candidates.push({
        sizes: counts,
        sums: amounts,
        spineExponent,
        leafExponents: counts.map((count, color) => lambda * ((vertices + 1) * amounts[color] + count)),
      });
    }
  }
  return candidates;
}

function evaluationBasis(k, candidates, evaluate) {
  const basis = new Map();
  for (let q = 1; q <= candidates.length + 16 && basis.size < candidates.length; q++) {
    const values = Array.from({ length: k }, (_, color) => power(q, color));
    const sum = values.reduce((a, b) => a + b, 0);
    const leafBases = values.map(value => (sum - value) % prime);
    const row = candidates.map(({ spineExponent, leafExponents }) => {
      let value = power(q, spineExponent);
      for (let color = 0; color < k; color++) {
        value = (value * power(leafBases[color], leafExponents[color])) % prime;
      }
      return value;
    });
    if (evaluate) row.push(evaluate(q));
    addRow(basis, row);
  }
  // A nonzero full minor modulo prime is also nonzero over the rationals.
  assert.equal(basis.size, candidates.length);
  assert(!basis.has(candidates.length));
  return basis;
}

function check(k, vertices, sum) {
  const T = (vertices + 1) * (sum + 1);
  const C = ((vertices + 2) * (vertices + 1) / 2) * ((sum + 2) * (sum + 1) / 2);
  const thresholds = [vertices, k - 1, T - 1];
  if (k === 4) thresholds.push(C - 1 + 5 * C * (C - 1) / 6);
  const lambda = 1 + Math.floor(Math.max(...thresholds));
  const candidates = possibleGroups(k, vertices, sum, lambda);
  const basis = evaluationBasis(k, candidates);
  return { k, vertices, sum, lambda, rank: basis.size };
}

// Small end-to-end example. Counts are less than the modulus, so residues
// lift uniquely to the integer counts of proper colorings of the skeleton.
export function recoverThreeColorProfile(polynomial, lambda) {
  const order = (polynomial.findIndex(c => c !== 0n) + polynomial.findLastIndex(c => c !== 0n)) / 2;
  const vertices = order % lambda;
  const sum = ((order - vertices) / lambda - vertices) / (vertices + 1);
  assert(Number.isInteger(sum) && sum >= 0 && vertices > 0 && 3**vertices < prime);
  const candidates = possibleGroups(3, vertices, sum, lambda)
    .filter(({ sizes, sums }) => sizes.every((size, c) => size !== 0 || sums[c] === 0));
  const modularCoefficients = polynomial.map(c => Number(c % BigInt(prime)));
  const basis = evaluationBasis(3, candidates, q => modularCoefficients.reduceRight((acc, c) =>
    (acc * q + c) % prime, 0));
  const counts = Array(candidates.length).fill(0);
  for (let i = counts.length - 1; i >= 0; i--) {
    const row = basis.get(i);
    let value = row[counts.length];
    for (let j = i + 1; j < counts.length; j++) {
      value -= (row[j] * counts[j]) % prime;
      if (value < 0) value += prime;
    }
    assert(value <= 3**vertices);
    counts[i] = value;
  }
  return candidates.flatMap(({ sizes, sums }, i) => counts[i] ? [{ sizes, sums, number: BigInt(counts[i]) }] : []);
}

if (import.meta.main) {
  for (const [k, vertices, sum] of [
    [3, 1, 0], [3, 2, 2], [3, 3, 1], [3, 4, 0], [3, 4, 2],
    [4, 1, 0], [4, 2, 1], [4, 2, 2], [4, 3, 1], [4, 3, 2],
  ]) {
    console.log(JSON.stringify(check(k, vertices, sum)));
  }
}
