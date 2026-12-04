import assert from 'node:assert/strict';
import { writeFileSync } from 'node:fs';
import { specialization } from './coloring-polynomial.mjs';
import { addEquation, substitute } from './verify-seven-mark-energy.mjs';

const args = process.argv.slice(2);
const comparisonLengths = { '--five': 5, '--six': 6, '--seven': 7 };
const selected = comparisonLengths[args[0]];
const longerLength = selected ?? 4;
if (selected) args.shift();
const [option, filename] = args;
assert(option === undefined || (option === '--lean' && filename));

function spineWords(length) {
  const result = [];
  function visit(prefix) {
    if (prefix.length === length) result.push(prefix);
    else for (let c = 0; c < 4; c++) if (c !== prefix.at(-1)) visit([...prefix, c]);
  }
  visit([]);
  return result;
}
const words = { 3: spineWords(3), [longerLength]: spineWords(longerLength) };

// Work in Z[ω][x]/(x^4), where q=ω+(1-ω)x and ω²=-1-ω.
const zero = [0n, 0n], one = [1n, 0n];
const omega = [0n, 1n], alpha = [1n, -1n];
const add = ([a, b], [c, d]) => [a + c, b + d];
const multiply = ([a, b], [c, d]) => [a * c - b * d, a * d + b * c - b * d];
const negate = ([a, b]) => [-a, -b];
const constant = value => [value, zero, zero, zero];
const seriesAdd = (a, b) => a.map((value, i) => add(value, b[i]));

function seriesMultiply(a, b) {
  const result = constant(zero);
  for (let i = 0; i < 4; i++) for (let j = 0; i + j < 4; j++) {
    result[i + j] = add(result[i + j], multiply(a[i], b[j]));
  }
  return result;
}

function seriesPower(series, exponent) {
  let result = constant(one);
  for (let i = 0; i < exponent; i++) result = seriesMultiply(result, series);
  return result;
}

function seriesInverse(series) {
  assert.deepEqual(series[0], one);
  const inverse = constant(one);
  for (let i = 1; i < 4; i++) for (let j = 1; j <= i; j++) {
    inverse[i] = add(inverse[i], negate(multiply(series[j], inverse[i - j])));
  }
  return inverse;
}

const q = [omega, alpha, zero, zero];
const colorPowers = [constant(one), q, seriesPower(q, 2), seriesPower(q, 3)];
const loads = [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]].map(colors =>
  colors.map(color => colorPowers[color]).reduce(seriesAdd));
const byAlpha = row => row.map(value => multiply(value, [2n, 1n]).map(coefficient => {
  assert.equal(coefficient % 3n, 0n);
  return coefficient / 3n;
}));
const inverseA = seriesInverse(byAlpha(loads[1]));
const ratios = loads.map(row => seriesMultiply(byAlpha(row), inverseA));
assert.deepEqual(ratios[2][0], [1n, 1n]);
assert.deepEqual(ratios[2][1], zero);

const local = new Map();
function localSeries(leaves, color) {
  const key = `${leaves},${color}`;
  if (!local.has(key)) local.set(key, seriesMultiply(colorPowers[color], seriesPower(ratios[color], leaves)));
  return local.get(key);
}

function normalizedJet(leaves) {
  const colors = [0, 1, 2, 3];
  let state = colors.map(color => localSeries(leaves[0], color));
  for (const e of leaves.slice(1)) {
    const previous = state;
    state = colors.map(color => seriesMultiply(localSeries(e, color),
      previous.filter((_, c) => c !== color).reduce(seriesAdd)));
  }
  return state.reduce(seriesAdd);
}

function lowCoefficients(leaves) {
  const result = Array(6).fill(0n);
  for (const word of words[leaves.length]) {
    let degree = 0, linear = 0, second = 0, third = 0;
    for (const [i, color] of word.entries()) {
      const e = leaves[i];
      degree += color === 0 ? e : color;
      if (color !== 1) linear += e;
      if (color !== 2) second += e;
      third += color === 1 || color === 2 ? e : -e;
    }
    if (degree <= 5) result[degree] += 1n;
    if (degree <= 4) result[degree + 1] += BigInt(linear);
    if (degree <= 3) result[degree + 2] += BigInt(linear * (linear - 1) / 2 + second);
    if (degree <= 2) result[degree + 3] += BigInt(linear * (linear - 1) * (linear - 2) / 6 + linear * second + third);
  }
  return result;
}

const table = new Map();
function features(leaves) {
  const key = leaves.join();
  const saved = table.get(key);
  if (saved) return saved;
  const N = leaves.reduce((sum, n) => sum + n, leaves.length);
  const low = lowCoefficients(leaves);
  const normalized = normalizedJet(leaves);
  // Comparing at common order N removes the same A power from both sides.
  const balanced = seriesMultiply(seriesPower(loads[1], longerLength - leaves.length), normalized);
  const result = { N, low, balanced, affine: [BigInt(N), low[5], ...balanced.slice(2).flat()] };
  table.set(key, result);
  return result;
}

function initialKey({ N, low, balanced }) {
  return [BigInt(N % 6), ...low.slice(2, 5), ...balanced.slice(0, 2).flat()].join();
}

function* representatives(length, prefix = []) {
  if (prefix.length === length) {
    const position = prefix.findIndex((e, i) => e !== prefix[length - 1 - i]);
    if (position < 0 || prefix[position] < prefix[length - 1 - position]) yield prefix;
    return;
  }
  const low = prefix.length === 0 || prefix.length === length - 1 ? 1 : 0;
  // 0..3 are fixed; 4..9 are first admissible representatives modulo 6.
  for (let e = low; e <= 9; e++) yield* representatives(length, [...prefix, e]);
}

function* longerRepresentatives(length) {
  if (length <= 5) {
    yield* representatives(length);
    return;
  }
  // Only templates with possible q^4 terms can agree with a three-spine tree.
  if (length === 6) {
    for (let a = 1; a <= 9; a++) for (let c = 0; c <= 9; c++) for (let e = 0; e <= 9; e++) {
      yield [a, 0, c, 0, e, 1];
    }
    return;
  }
  for (const [a, c, e, g] of representatives(4)) yield [a, 0, c, 0, e, 0, g];
}

let independentChecks = 0;
for (const leaves of [...representatives(3), ...longerRepresentatives(longerLength)]) {
  if (leaves.some(e => e > 4)) continue;
  const row = specialization(leaves.map(e => e + 1));
  const jet = row.reduceRight((state, coefficient) =>
    seriesAdd(seriesMultiply(state, q), constant([coefficient, 0n])), constant(zero));
  assert.deepEqual(seriesMultiply(normalizedJet(leaves), seriesPower(loads[1], leaves.reduce((a, b) => a + b))), jet);
  assert.deepEqual(lowCoefficients(leaves), row.slice(0, 6));
  independentChecks++;
}

function affineColumns(leaves) {
  const base = features(leaves).affine;
  const free = leaves.flatMap((e, i) => e >= 4 ? [i] : []);
  const coefficients = free.map(i => {
    const next = leaves.slice();
    next[i] += 6;
    return features(next).affine.map((value, j) => value - base[j]);
  });
  const simultaneous = leaves.slice();
  for (const [j, i] of free.entries()) simultaneous[i] += 6 * (j + 1);
  assert.deepEqual(features(simultaneous).affine, base.map((value, i) =>
    coefficients.reduce((sum, row, j) => sum + row[i] * BigInt(j + 1), value)));
  return [base, coefficients];
}

function comparisonColumns(first, second) {
  const firstLow = features(first).low, secondLow = features(second).low;
  assert.deepEqual(firstLow.slice(0, 3), [0n, 0n, 0n]);
  assert.deepEqual(secondLow.slice(0, 3), [0n, 0n, 0n]);
  const [A, a] = affineColumns(first), [B, b] = affineColumns(second);
  return [A.map((value, i) => value - B[i]), ...a, ...b.map(row => row.map(x => -x))];
}

function compare(columns) {
  let equations = [];
  for (let i = 0; i < columns[0].length; i++) {
    const form = columns.map(row => row[i]);
    if (substitute(equations, form, 1n).exponent.every(x => x === 0n)) continue;
    equations = addEquation(equations, form);
    if (!equations) return 'inconsistent';
  }
  for (let i = 1; i < columns.length; i++) {
    const coordinate = columns.map((_, j) => j === i ? 1n : 0n);
    const { exponent: numerator, denominator } = substitute(equations, coordinate, 1n);
    if (numerator[0] < 0n && numerator.slice(1).every(x => x <= 0n)) return 'negative';
    if (numerator[0] % denominator !== 0n && numerator.slice(1).every(x => x === 0n)) return 'noninteger';
  }
  return 'unresolved';
}

function leanCertificate(index, left, right, columns) {
  const variables = columns.slice(1).map((_, i) => `x${i + 1}`);
  const parameters = variables.length ? ` (${variables.join(' ')} : Int)` : '';
  const assumptions = variables.map((variable, i) => `    (n${i + 1} : 0 ≤ ${variable})`);
  for (let i = 0; i < columns[0].length; i++) {
    const [a, ...other] = columns.map(column => column[i]);
    if (a === 0n && other.every(x => x === 0n)) continue;
    const expression = [`(${a} : Int)`, ...other.flatMap((value, j) => value === 0n ? [] :
      [`(${value}) * ${variables[j]}`])].join(' + ');
    assumptions.push(`    (h${i + 1} : ${expression} = 0)`);
  }
  return [`-- ${left.join(', ')} versus ${right.join(', ')}`, `theorem case${index}${parameters}`,
    ...assumptions, '    : False := by omega', ''].join('\n');
}

const short = new Map();
const counts = [0, 0];
for (const leaves of representatives(3)) {
  const signature = initialKey(features(leaves));
  if (!short.has(signature)) short.set(signature, []);
  short.get(signature).push(leaves);
  counts[0]++;
}
let affineComparisons = 0;
const exclusions = { inconsistent: 0, negative: 0, noninteger: 0 };
const certificates = [];
for (const leaves of longerRepresentatives(longerLength)) {
  for (const first of short.get(initialKey(features(leaves))) ?? []) {
    const columns = comparisonColumns(first, leaves);
    const reason = compare(columns);
    assert.notEqual(reason, 'unresolved', `unresolved pair ${first} versus ${leaves}`);
    exclusions[reason]++;
    affineComparisons++;
    if (filename) certificates.push(leanCertificate(affineComparisons, first, leaves, columns));
  }
  counts[1]++;
}
const namespace = { 4: 'ShortSpineCrossLengthArithmetic', 5: 'ThreeFiveSpineArithmetic',
  6: 'ThreeSixSpineArithmetic', 7: 'ThreeSevenSpineArithmetic' }[longerLength];
if (filename) writeFileSync(filename, ['import Std', '',
  '-- Generated by check-three-four-spine.mjs from exact affine coefficients.',
  'set_option linter.unusedVariables false', '', `namespace ${namespace}`, '',
  ...certificates, ...certificates.map((_, i) => `#print axioms case${i + 1}`), '',
  `end ${namespace}`, ''].join('\n'));
console.log({ longerLength, threeRepresentatives: counts[0], longerRepresentatives: counts[1], affineComparisons, exclusions, independentChecks });
