import assert from 'node:assert/strict';

const p = 1_048_573;
const qValues = [47, 213];

function weights(q, count) {
  const colors = [1, q, q * q % p];
  const total = colors.reduce((a, b) => a + b, 0);
  const values = [colors];
  for (let k = 1; k < count; k++) {
    values.push(values[k - 1].map((v, i) => v * (total - colors[i]) % p));
  }
  return values;
}

function exactValue(parts) {
  // At this base, every polynomial coefficient fits in a single digit.
  const n = parts.reduce((a, b) => a + b, 0);
  const q = 3n * (1n << BigInt(n - 1)) + 1n;
  const colors = [1n, q, q * q];
  const total = 1n + q + q * q;
  let states = null;
  for (const part of parts) {
    const previous = states?.reduce((a, b) => a + b, 0n);
    states = colors.map((color, i) =>
      color * (total - color) ** BigInt(part - 1) * (states ? previous - states[i] : 1n));
  }
  return states.reduce((a, b) => a + b, 0n);
}

function decode(mask, n) {
  const parts = [];
  let previous = 0;
  for (let i = 2; i <= n - 2; i++) {
    if (mask & 2 ** i) {
      parts.push(i - previous);
      previous = i;
    }
  }
  parts.push(n - previous);
  return parts;
}

function bipartition(parts, n) {
  const size = parts.reduce((sum, a, i) => sum + (i % 2 ? a - 1 : 1), 0);
  return Math.min(size, n - size);
}

function canonical(parts) {
  for (let i = 0, j = parts.length - 1; i < j; i++, j--) {
    if (parts[i] !== parts[j]) return parts[i] < parts[j];
  }
  return true;
}

function knownPair(left, right, n) {
  const format = parts => (canonical(parts) ? parts : parts.toReversed()).join(',');
  const a = format(left);
  const b = format(right);
  const same = (x, y) => (a === format(x) && b === format(y)) || (b === format(x) && a === format(y));
  if (n === 12) return same([5, 4, 3], [4, 5, 3]);
  const j = (n - 12) / 2;
  return Number.isInteger(j) && j >= 1 && same([5, j, j, 4, 3], [4, j, j, 5, 3]);
}

function search(n) {
  const [a, b] = qValues.map(q => weights(q, n));
  const seen = new Map();
  const buckets = new Map();
  const parts = [];
  const extra = [];
  let count = 0;
  let matches = 0;

  function test(mask, leftFingerprint, rightFingerprint) {
    if (!canonical(parts)) return;
    count++;
    const key = leftFingerprint * p + rightFingerprint;
    const first = seen.get(key);
    if (first === undefined) {
      seen.set(key, mask);
      return;
    }
    const others = buckets.get(key) ?? [first];
    const side = bipartition(parts, n);
    for (const otherMask of others) {
      const other = decode(otherMask, n);
      if (bipartition(other, n) === side || exactValue(other) !== exactValue(parts)) continue;
      matches++;
      if (!knownPair(other, parts, n)) extra.push([other, [...parts]]);
    }
    others.push(mask);
    buckets.set(key, others);
  }

  function visit(used, mask, x, y, z, u, v, w) {
    for (let part = 1; part <= n - used; part++) {
      const end = used + part;
      if (end === n && part < 2) continue;
      if (end === n - 1) continue;
      const [ax, ay, az] = a[part - 1];
      const [bu, bv, bw] = b[part - 1];
      const xx = ax * (y + z) % p;
      const yy = ay * (x + z) % p;
      const zz = az * (x + y) % p;
      const uu = bu * (v + w) % p;
      const vv = bv * (u + w) % p;
      const ww = bw * (u + v) % p;
      parts.push(part);
      if (end === n) test(mask, (xx + yy + zz) % p, (uu + vv + ww) % p);
      else visit(end, mask + 2 ** end, xx, yy, zz, uu, vv, ww);
      parts.pop();
    }
  }

  for (let first = 2; first <= n - 2; first++) {
    parts.push(first);
    visit(first, 2 ** first, ...a[first - 1], ...b[first - 1]);
    parts.pop();
  }
  // Burnside count for nonempty cut sets modulo reflection.
  const cuts = n - 3;
  assert.equal(count, (2 ** cuts + 2 ** Math.ceil(cuts / 2)) / 2 - 1);
  return { n, count, matches, extra };
}

assert.equal(exactValue([5, 4, 3]), exactValue([4, 5, 3]));
assert.notEqual(bipartition([5, 4, 3], 12), bipartition([4, 5, 3], 12));
const first = Number(process.argv[2] ?? 4);
const last = Number(process.argv[3] ?? 25);
assert(Number.isInteger(first) && Number.isInteger(last) && first >= 4 && first <= last && last <= 28);
for (let n = first; n <= last; n++) console.log(JSON.stringify(search(n)));
