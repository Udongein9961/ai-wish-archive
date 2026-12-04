import assert from 'node:assert/strict';

const abs = (x) => x < 0n ? -x : x;
export const evalAt = (p, x) => p.reduceRight((total, c) => total * x + c, 0n);
const sign = (x) => x < 0n ? -1n : x > 0n ? 1n : 0n;

function differences(p) {
  const rows = [[1n], [1n, 1n], [1n, 2n, 1n], [1n, 3n, 3n, 1n]];
  return p.slice(1).map((_, i) => p.slice(i + 1).reduce((total, c, j) => total + c * rows[i + j + 1][i], 0n));
}

function firstTrue(low, high, condition) {
  while (low < high) {
    const middle = (low + high) / 2n;
    if (condition(middle)) high = middle;
    else low = middle + 1n;
  }
  return low;
}

// Return each integer index where the sign differs from the previous index.
// A change in the sign of the forward difference marks a boundary between
// monotone segments, so each zero crossing inside a segment can be bisected.
function signChanges(polynomial, lo, hi) {
  if (polynomial.length <= 1 || lo >= hi) return [];
  const cuts = [lo, ...signChanges(differences(polynomial), lo, hi - 1n), hi];
  const changes = [];
  for (let i = 1; i < cuts.length; i++) {
    const [left, right] = [cuts[i - 1], cuts[i]];
    const a = evalAt(polynomial, left), b = evalAt(polynomial, right);
    if (sign(a) === sign(b)) continue;
    const direction = sign(b - a);
    for (const threshold of [0n, 1n]) {
      const crossing = firstTrue(left, right + 1n, n => direction * evalAt(polynomial, n) >= threshold);
      if (crossing > left && crossing <= right && !changes.includes(crossing)) changes.push(crossing);
    }
  }
  return changes;
}

export function admissibleRoots(polynomial) {
  let end = polynomial.length;
  while (end > 0 && polynomial[end - 1] === 0n) end--;
  assert(end > 0, 'Moment difference vanishes as a polynomial');
  const p = polynomial.slice(0, end);
  if (end <= 1) return [];
  const lead = abs(p.at(-1));
  const bound = 2n + p.slice(0, -1).reduce((maximum, x) => abs(x) > maximum ? abs(x) : maximum, 0n) / lead;
  const roots = evalAt(p, -1n) === 0n ? [-1n] : [];
  for (const start of [1n, ...signChanges(p, 1n, bound)]) {
    for (let n = start; n <= bound && evalAt(p, n) === 0n; n++) {
      if (n % 2n === 1n) roots.push(n);
    }
  }
  return roots;
}

assert.deepEqual(admissibleRoots([81n, 63n, -17n, 1n]), [-1n, 9n]);
assert.deepEqual(admissibleRoots([-6n, 11n, -6n, 1n]), [1n, 3n]);
assert.deepEqual(admissibleRoots([-2n, 0n, 1n]), []);
const largeRoot = 92651009442591n;
assert.deepEqual(admissibleRoots([largeRoot ** 2n, -2n * largeRoot, 1n]), [largeRoot]);

