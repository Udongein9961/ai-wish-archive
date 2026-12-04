import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import { scaledDistanceValue } from './negative-three-shape-inversion.mjs';

const modulo = (a, n) => (a % n + n) % n;
const width = mode => mode === 'parity' ? 2 : mode === 'split-even' ? 3 : 4;
const zeros = mode => Array(width(mode)).fill(0);
const category = (phase, mode) => {
  const residue = modulo(phase, 4);
  if (mode === 'parity') return residue % 2;
  if (mode === 'split-even') return residue % 2 === 1 ? 0 : residue === 0 ? 1 : 2;
  return residue;
};

function histogram(points, mode) {
  const counts = zeros(mode);
  for (let i = 1; i < points.length; i++) counts[category(i, mode)] += points[i] - points[i - 1];
  return counts;
}

function runFeasible(T, s, before, residueBudget, endCount, mode, supportsOnly = false) {
  if (residueBudget.some(n => n < 0) || residueBudget.reduce((a, b) => a + b, 0) !== T) return false;
  if (s === 0) return endCount === 0 && residueBudget[category(before, mode)] === T;
  if (!supportsOnly && s > T + 1) return false;
  for (const left of [0, 1]) for (const right of [0, 1]) {
    if (left + right !== endCount || s < endCount) continue;
    const minimum = zeros(mode);
    for (let run = 0; run <= s; run++) {
      if ((run === 0 && left === 1) || (run === s && right === 1)) continue;
      minimum[category(before + run, mode)]++;
    }
    if (residueBudget.every((n, i) => (minimum[i] === 0) === (n === 0) &&
      (supportsOnly || n >= minimum[i]))) return true;
  }
  return false;
}

function mirrorEvents(points) {
  const H = points.at(-1), marked = new Set(points);
  return [...new Set(points.map(x => Math.min(x, H - x)))].sort((a, b) => a - b)
    .filter(i => 2 * i < H)
    .map(i => ({ i, left: Number(marked.has(i)), right: Number(marked.has(H - i)) }));
}

function branches(points, mode, supportsOnly = false) {
  const H = points.at(-1), events = mirrorEvents(points), asym = events.filter(({ left, right }) => left !== right);
  const results = [];
  if (asym.length < 2) return results;
  const j = asym[0];
  const known = histogram(points, mode);
  const budgets = mode === 'full' && known[1] !== known[3] ? [known, [known[0], known[3], known[2], known[1]]] : [known];
  for (const e of asym.slice(1)) {
    const k = j.i + e.i;
    if (supportsOnly ? 2 * k >= H : k >= Math.floor(H / 2)) continue;
    const q = events.find(({ i }) => i === k);
    const endCount = modulo((q ? q.left + q.right : 0) - (j.left - j.right) * (e.left - e.right), 3);
    const prefix = events.filter(({ i }) => i < k);
    const choices = asym.filter(({ i }) => e.i < i && i < k);
    for (let mask = 0n; mask < 2n ** BigInt(choices.length); mask++) {
      const flipped = new Set([e.i, ...choices.filter((_, index) => (mask >> BigInt(index)) % 2n === 1n).map(({ i }) => i)]);
      let l = 0, r = 0;
      const head = zeros(mode);
      for (const [index, { i, left, right }] of prefix.entries()) {
        if (flipped.has(i)) { l += right; r += left; } else { l += left; r += right; }
        const gap = (prefix[index + 1]?.i ?? k) - i;
        head[category(l, mode)] += gap;
        head[category(-r, mode)] += gap;
      }
      const T = H - 2 * k, s = points.length - l - r;
      for (const [order, total] of budgets.entries()) {
        const leftOver = total.map((n, index) => n - head[index]);
        const survives = runFeasible(T, s, l, leftOver, endCount, mode, supportsOnly);
        results.push({ e: e.i, k, order, flipped: [...flipped], s, l, endCount, leftOver, survives });
      }
    }
  }
  return results;
}

function* distributions(total, size, prefix = []) {
  if (size === 1) { yield [...prefix, total]; return; }
  for (let n = 0; n <= total; n++) yield* distributions(total - n, size - 1, [...prefix, n]);
}

// Compare the run criterion against independently enumerating every possible tail.
let tailChecks = 0;
for (let T = 1; T <= 7; T++) for (const mode of ['parity', 'split-even', 'full']) {
  for (let before = 0; before < 4; before++) {
    const actual = new Set();
    for (let mask = 0; mask < 2 ** (T + 1); mask++) {
      let add = 0;
      const counts = zeros(mode);
      for (let i = 0; i <= T; i++) {
        if ((mask & 2 ** i) !== 0) add++;
        if (i < T) counts[category(before + add, mode)]++;
      }
      const ends = Number((mask & 1) !== 0) + Number((mask & 2 ** T) !== 0);
      actual.add(`${add}:${ends}:${counts}`);
    }
    for (let s = 0; s <= T + 1; s++) for (let ends = 0; ends <= 2; ends++) {
      for (const counts of distributions(T, width(mode))) {
        assert.equal(runFeasible(T, s, before, counts, ends, mode), actual.has(`${s}:${ends}:${counts}`));
        tailChecks++;
      }
    }
  }
}

const examples = [
  { points: [0, 10, 16, 28, 42, 44, 63, 81], weaker: 'parity', stronger: 'split-even' },
  { points: [0, 6, 14, 18, 25, 70, 94, 102], weaker: 'split-even', stronger: 'full' },
];
let exampleChecks = 0;
for (const { points, weaker, stronger } of examples) {
  for (const n of [1, 2, 11]) for (const reverse of [false, true]) {
    const H = n * points.at(-1);
    const data = points.map(i => reverse ? H - n * i : n * i).sort((a, b) => a - b);
    assert(branches(data, weaker).some(b => b.survives));
    const exact = branches(data, stronger);
    assert(exact.some(b => b.leftOver.every(n => n >= 0)));
    assert(exact.every(b => !b.survives));
    assert(branches(data, stronger, true).every(b => !b.survives));
    exampleChecks++;
  }
}

// True equal-value examples are preserved whenever the supplied statistics agree.
let actualCollisions = 0;
for (const [x, y] of [
  [[0, 1, 4, 5, 6, 10, 11, 13], [0, 1, 2, 3, 4, 7, 10, 13]],
  [[0, 1, 2, 7, 8, 13, 15, 20], [0, 1, 2, 5, 6, 10, 12, 20]],
  [[0, 1, 6, 11, 12, 14, 15, 18], [0, 1, 4, 5, 6, 12, 15, 18]],
]) {
  assert.equal(scaledDistanceValue(x), scaledDistanceValue(y));
  assert.deepEqual(histogram(x, 'split-even'), histogram(y, 'split-even'));
  for (const points of [x, y]) assert(branches(points, 'split-even').some(b => b.survives));
  actualCollisions++;
}

// Obtain the four-class histogram for the H=102 example from the literal P4 jet.
const target = examples[1].points;
const [N0, N1, N2, N3] = histogram(target, 'full');
const margin = Math.floor((N1 + N3) / 2);
let rootJetChecks = 0;
for (const r of [3, 5]) {
  const marks = new Set(target.map(x => x + margin));
  const parts = Array.from({ length: target.at(-1) + 1 + 2 * margin }, (_, i) => marks.has(i) ? r : 4);
  const order = parts.reduce((n, x) => n + x, 0);
  const [P, second] = specialization(parts).reduce(([value, jet], c, i) => {
    if (i % 2 === 1) return [value, jet];
    const signed = i % 4 === 0 ? c : -c;
    return [value + signed, jet + BigInt(2 * i - 3 * order) ** 2n * signed];
  }, [0n, 0n]);
  const diagonal = parts.reduce((n, x) => n + BigInt(32 * x - 11 * x * x - 16), 0n);
  const z = n => (-3n) ** BigInt(n);
  const numerator = z(N0 + 2 * margin) * (second - P * diagonal);
  assert.equal(numerator % (2n * P), 0n);
  const scaledJet = numerator / (2n * P);
  const factor = ((1n - z(margin)) / 4n) ** 2n;
  const residual = (scaledJet - 16n * factor * z(N2)) % z(margin);
  assert.notEqual(residual, 0n);
  const minimal = Math.min(N1, N3);
  assert.equal(residual % z(minimal), 0n);
  assert.notEqual(residual % z(minimal + 1), 0n);
  rootJetChecks++;
}

console.log({ tailChecks, exampleChecks, actualCollisions, rootJetChecks });
