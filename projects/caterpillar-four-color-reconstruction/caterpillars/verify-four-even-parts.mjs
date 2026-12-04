import assert from 'node:assert/strict';

const order = 3;
const binomial = [[1n], [1n, 1n], [1n, 2n, 1n], [1n, 3n, 3n, 1n]];
const powersOfI = [[1n, 0n], [0n, 1n], [-1n, 0n], [0n, -1n]];

function add([a, b], [c, d]) {
  return [a + c, b + d];
}

function multiply([a, b], [c, d]) {
  return [a * c - b * d, a * d + b * c];
}

function scale([a, b], factor) {
  return [a * factor, b * factor];
}

function zero() {
  return Array.from({ length: order + 1 }, () => [0n, 0n]);
}

function product(a, b) {
  return binomial.map((row, derivative) => row.reduce((sum, coefficient, j) =>
    add(sum, scale(multiply(a[j], b[derivative - j]), coefficient)), [0n, 0n]));
}

// Derivatives with respect to z at q = i exp(z), with each leaf a separate vertex.
function derivativesAtI(parts) {
  const parent = parts.map((_, i) => i - 1);
  for (let i = 0; i < parts.length; i++) {
    for (let j = 1; j < parts[i]; j++) parent.push(i);
  }
  const monomials = powersOfI.map((phase, color) =>
    Array.from({ length: order + 1 }, (_, d) => scale(phase, BigInt(color) ** BigInt(d))));
  const states = parent.map(() => [...monomials]);
  for (let i = parent.length - 1; i > 0; i--) {
    for (let color = 0; color < 4; color++) {
      const choices = zero();
      for (let other = 0; other < 4; other++) {
        if (other === color) continue;
        for (let d = 0; d <= order; d++) choices[d] = add(choices[d], states[i][other][d]);
      }
      const p = parent[i];
      states[p][color] = product(states[p][color], choices);
    }
  }
  return states[0].reduce((sum, state) => sum.map((z, d) => add(z, state[d])), zero());
}

function statistics(parts) {
  const a = parts.map(BigInt);
  const r = a.map((b) => b - 1n);
  const length = parts.length;
  const scale = 3n ** BigInt(length - 1);
  const scaledPowers = a.map((_, j) => (-1n) ** BigInt(j) * 3n ** BigInt(length - 1 - j));
  const N = a.reduce((sum, b) => sum + b);
  let T = 0n, L = 0n, U = 0n;
  for (let i = 0; i < length; i++) {
    T += a[i] * a[i] * scale;
    U += r[i] ** 3n * scale;
    let interval = r[i];
    for (let j = i + 1; j < length; j++) {
      const weight = scaledPowers[j - i];
      T += 2n * a[i] * a[j] * weight;
      L += (a[i] + a[j]) * weight;
      interval += r[j];
      // Inclusion-exclusion forces both interval endpoints to appear in the triple.
      U += (interval ** 3n - (interval - r[i]) ** 3n - (interval - r[j]) ** 3n
        + (interval - r[i] - r[j]) ** 3n) * weight;
    }
  }
  return { N, T, L, U, scale };
}

function canonical(parts) {
  for (let i = 0, j = parts.length - 1; i < j; i++, j--) {
    if (parts[i] !== parts[j]) return parts[i] < parts[j];
  }
  return true;
}

function mirrorSums(parts) {
  return parts.map((a, i) => a + parts[parts.length - 1 - i]);
}

function valueAtTwo(parts, modulus) {
  const colors = [1n, 2n, 4n, 8n];
  let state = null;
  for (const part of parts) {
    const total = state?.reduce((sum, value) => sum + value, 0n);
    state = colors.map((color, i) => color * (15n - color) ** BigInt(part - 1) *
      (state ? total - state[i] : 1n) % modulus);
  }
  return state.reduce((sum, value) => sum + value, 0n) % modulus;
}

function checkPair(a, b, sa, sb) {
  assert.equal(sa.N, sb.N);
  assert.equal(sa.scale, sb.scale);
  assert.equal(sa.T, sb.T);
  assert.equal(sa.L, sb.L);
  assert.deepEqual(mirrorSums(a), mirrorSums(b));
  const da = derivativesAtI(a), db = derivativesAtI(b);
  assert.deepEqual(da.slice(0, 3), db.slice(0, 3));
  const [r, s] = da[3].map((z, i) => z - db[3][i]);
  assert.equal(r, 0n);
  assert.equal(sa.scale * s, -6n * da[0][0] * (sa.U - sb.U));
}

const maxSpine = 7;
const palette = [4, 8, 12, 16];
let compositions = 0, equalQuadraticPairs = 0, equalCubicPairs = 0;
for (let length = 1; length <= maxSpine; length++) {
  const seen = new Map();
  for (let word = 0; word < 4 ** length; word++) {
    const parts = Array.from({ length }, (_, i) => palette[Math.floor(word / 4 ** i) % 4]);
    if (!canonical(parts)) continue;
    compositions++;
    const s = statistics(parts);
    const key = [s.N, s.T, s.L].join(',');
    const tied = seen.get(key) ?? [];
    for (const [other, otherStats] of tied) {
      checkPair(parts, other, s, otherStats);
      equalQuadraticPairs++;
      if (s.U === otherStats.U) equalCubicPairs++;
    }
    tied.push([parts, s]);
    seen.set(key, tied);
  }
}

const alternating = (a) => a.reduce((sum, b, i) => sum + (i % 2 === 0 ? b : -b), 0);
const a = [16, 12, 8, 4, 4, 4], b = [16, 8, 4, 8, 8, 4];
const sa = statistics(a), sb = statistics(b);
assert.equal(Math.abs(alternating(a)), Math.abs(alternating(b)));
checkPair(a, b, sa, sb);
assert.notEqual(sa.U, sb.U);

const levelsA = [0, 2, 3, 1, 1, 0, 1, 0, 3, 3];
const levelsB = [0, 2, 0, 0, 1, 0, 2, 3, 3, 3];
const modulus = 1000003n;
const cubicBoundary = [0, 1].map((j) => {
  const base = 4 + 12 * j, step = 8 + 32 * j;
  const left = levelsA.map((x) => base + step * x), right = levelsB.map((x) => base + step * x);
  const statsA = statistics(left), statsB = statistics(right);
  assert.equal(statsA.U, statsB.U);
  assert.equal(Math.abs(alternating(left)), Math.abs(alternating(right)));
  checkPair(left, right, statsA, statsB);
  const vA = valueAtTwo(left, modulus), vB = valueAtTwo(right, modulus);
  assert.notEqual(vA, vB);
  return { base, step, N: statsA.N.toString(), valueResiduesAtTwo: [vA.toString(), vB.toString()] };
});

console.log(JSON.stringify({ palette, maxSpine, compositions, equalQuadraticPairs,
  equalCubicPairs, equalAlternatingExample: { a, b, alternating: alternating(a),
    cubicNumerators: [sa.U.toString(), sb.U.toString()], denominator: sa.scale.toString() },
  cubicBoundary, modulus: modulus.toString() }));
