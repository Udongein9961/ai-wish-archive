import assert from "node:assert/strict";
import { writeFileSync } from "node:fs";
import { specialization } from "./coloring-polynomial.mjs";
import { addEquation, substitute } from "./verify-seven-mark-energy.mjs";
import { integerLattice } from "./check-four-long-spine.mjs";

const zero = [0n, 0n];
const one = [1n, 0n];
const omega = [0n, 1n];
const scale = [1n, -1n];
const add = ([a, b], [c, d]) => [a + c, b + d];
const subtractPair = ([a, b], [c, d]) => [a - c, b - d];
const times = ([a, b], [c, d]) => [a * c - b * d, a * d + b * c - b * d];
const colors = [0, 1, 2, 3];
const precision = 4;
const constant = value => [value, ...Array(precision - 1).fill(zero)];
const plus = (a, b) => a.map((value, i) => add(value, b[i]));

function multiply(a, b) {
  const result = constant(zero);
  for (let i = 0; i < precision; i++) {
    if (a[i][0] === 0n && a[i][1] === 0n) continue;
    for (let j = 0; i + j < precision; j++) {
      if (b[j][0] === 0n && b[j][1] === 0n) continue;
      result[i + j] = add(result[i + j], times(a[i], b[j]));
    }
  }
  return result;
}

const q = [omega, scale, ...Array(precision - 2).fill(zero)];
const qPowers = [constant(one)];
for (let c = 1; c <= 3; c++) qPowers.push(multiply(qPowers[c - 1], q));
const leafFactor = colors.map(c => qPowers.filter((_, d) => d !== c).reduce(plus));
const divideScale = series => series.map(value => times(value, [2n, 1n]).map(coordinate => {
  assert.equal(coordinate % 3n, 0n);
  return coordinate / 3n;
}));
const unit = divideScale(leafFactor[1]);
const inverse = constant(one);
for (let i = 1; i < precision; i++) {
  for (let j = 1; j <= i; j++) inverse[i] = subtractPair(inverse[i], times(unit[j], inverse[i - j]));
}
const ratio = leafFactor.map(series => multiply(divideScale(series), inverse));
assert.deepEqual(ratio[2].slice(0, 2), [[1n, 1n], zero]);

const local = new Map();
function localSeries(c, leaves) {
  const key = `${c},${leaves}`;
  if (local.has(key)) return local.get(key);
  let term = qPowers[c];
  for (let i = 0; i < leaves; i++) term = multiply(term, ratio[c]);
  local.set(key, term);
  return term;
}

function normalizedJet(leaves) {
  let states;
  for (const count of leaves) {
    const previous = states;
    states = colors.map(c => {
      const factor = localSeries(c, count);
      return previous ? multiply(factor, previous.filter((_, j) => j !== c).reduce(plus)) : factor;
    });
  }
  const result = states.reduce(plus);
  return leaves.length === 4 ? multiply(result, leafFactor[1]) : result;
}

function sumLowest(states) {
  const degree = Math.min(...states.map(([value]) => value));
  let leading = 0;
  let next = 0;
  for (const [d, a, b] of states) {
    if (d === degree) {
      leading += a;
      next += b;
    } else if (d === degree + 1) next += a;
  }
  return [degree, leading, next];
}

function lowest(leaves) {
  let states;
  for (const count of leaves) {
    const last = states;
    states = colors.map(c => {
      const [d, a, b] = last ? sumLowest(last.filter((_, i) => i !== c)) : [0, 1, 0];
      return [d + (c === 0 ? count : c), a, b + (c === 1 ? 0 : a * count)];
    });
  }
  return sumLowest(states);
}

const order = leaves => leaves.reduce((total, e) => total + e + 1, 0);
function atMinusOne(leaves) {
  const N = order(leaves);
  if (N % 2 === 1) return 0;
  let parity = 0;
  let even = 0;
  for (const e of leaves.slice(0, -1)) {
    parity = (parity + e + 1) % 2;
    if (parity === 0) even++;
  }
  return (-1) ** (N - 1 - even) * 3 ** even;
}

function feature(leaves, low = lowest(leaves)) {
  const [degree, leading, next] = low;
  const jet = normalizedJet(leaves);
  const N = order(leaves);
  return { degree, key: [N % 6, degree, leading, atMinusOne(leaves), ...jet.slice(0, 2).flat()].join(),
    value: [BigInt(N), BigInt(next), ...jet.slice(2, 4).flat()] };
}

function* types(length, prefix = []) {
  if (prefix.length === length) {
    const reverse = prefix.toReversed();
    const mismatch = prefix.findIndex((value, i) => value !== reverse[i]);
    if (mismatch < 0 || prefix[mismatch] < reverse[mismatch]) yield prefix;
    return;
  }
  const start = Number(prefix.length === 0 || prefix.length === length - 1);
  for (let e = start; e <= 10; e++) yield* types(length, [...prefix, e]);
}

function columns(leaves, featureAtBase) {
  const base = featureAtBase.value;
  return [base, ...leaves.flatMap((e, i) => {
    if (e < 5) return [];
    const shift = leaves.with(i, e + 6);
    return [feature(shift).value.map((value, j) => value - base[j])];
  })];
}

function differenceColumns(left, right) {
  return [left[0].map((x, i) => x - right[0][i]), ...left.slice(1),
    ...right.slice(1).map(column => column.map(value => -value))];
}

function affineSystem(forms) {
  let rows = [];
  for (let i = 0; i < forms[0].length; i++) {
    const form = forms.map(column => column[i]);
    if (substitute(rows, form, 1n).exponent.every(x => x === 0n)) continue;
    rows = addEquation(rows, form);
    if (rows === null) return "inconsistent";
  }
  for (let j = 1; j < forms.length; j++) {
    const coordinate = forms.map((_, i) => BigInt(i === j));
    const { exponent, denominator } = substitute(rows, coordinate, 1n);
    if (exponent[0] < 0n && exponent.slice(1).every(x => x <= 0n)) return "negative";
    if (exponent[0] % denominator !== 0n && exponent.slice(1).every(x => x === 0n)) return "noninteger";
  }
  return integerLattice(rows, forms.length - 1) ? "survivors" : "latticeEmpty";
}

function leanSystem(index, left, right, forms) {
  const variables = forms.slice(1).map((_, i) => `x${i + 1}`);
  const equations = forms[0].flatMap((_, i) => {
    const [constant, ...coefficients] = forms.map(column => column[i]);
    if (constant === 0n && coefficients.every(value => value === 0n)) return [];
    const terms = [`(${constant} : Int)`, ...coefficients.flatMap((value, j) =>
      value === 0n ? [] : [`(${value}) * ${variables[j]}`])];
    return [`    (h${i + 1} : ${terms.join(" + ")} = 0)`];
  });
  return [`-- ${left.join(", ")} versus ${right.join(", ")}`,
    `theorem case${index} (${variables.join(" ")} : Int)`, ...equations, "    : False := by omega", ""].join("\n");
}

function independentCheck(leaves) {
  const polynomial = specialization(leaves.map(e => e + 1));
  const degree = polynomial.findIndex(value => value !== 0n);
  const low = [degree, Number(polynomial[degree]), Number(polynomial[degree + 1])];
  assert.deepEqual(lowest(leaves), low);
  const sampled = polynomial.reduceRight((state, coefficient) =>
    plus(multiply(state, q), constant([coefficient, 0n])), constant(zero));
  let restored = normalizedJet(leaves);
  for (let i = 5; i < order(leaves); i++) restored = multiply(restored, leafFactor[1]);
  assert.deepEqual(sampled, restored);
  assert.equal(polynomial.reduceRight((total, coefficient) => coefficient - total, 0n),
    4n * BigInt(atMinusOne(leaves)));
}

const catalogs = new Map();
const [option, leanPath] = process.argv.slice(2);
assert(option === undefined || (option === "--lean" && leanPath));
const integerCases = [];
const counters = Object.fromEntries([5, 6].map(d => [d, Object.fromEntries([
  "fourTypes", "fiveTypes", "comparisons", "inconsistent", "negative", "noninteger", "latticeEmpty",
  "survivors"].map(key => [key, 0]))]));
let independentChecks = 0;
function checkSample(leaves, index) {
  if (index % 197 !== 1) return;
  const base = feature(leaves);
  const [value, ...slopes] = columns(leaves, base);
  let nextFree = 0;
  const combinations = Array.from({ length: slopes.length }, (_, i) => 2 + i);
  const lifted = leaves.map(e => e < 5 ? e : e + 6 * combinations[nextFree++]);
  const regained = feature(lifted);
  assert.equal(regained.key, base.key);
  const expected = value.map((x, j) => slopes.reduce((n, slope, i) =>
    n + slope[j] * BigInt(combinations[i]), x));
  assert.deepEqual(regained.value, expected);
  independentCheck(leaves);
  independentCheck(lifted);
  independentChecks += 2;
}
for (const leaves of types(4)) {
  const low = lowest(leaves);
  const stats = counters[low[0]];
  if (!stats) continue;
  stats.fourTypes++;
  checkSample(leaves, stats.fourTypes);
  const data = feature(leaves, low);
  const bucket = catalogs.get(data.key) ?? [];
  bucket.push([leaves, columns(leaves, data)]);
  catalogs.set(data.key, bucket);
}

for (const leaves of types(5)) {
  const low = lowest(leaves);
  const stats = counters[low[0]];
  if (!stats) continue;
  stats.fiveTypes++;
  checkSample(leaves, stats.fiveTypes);
  const data = feature(leaves, low);
  const matches = catalogs.get(data.key);
  if (!matches) continue;
  const right = columns(leaves, data);
  for (const [first, left] of matches) {
    stats.comparisons++;
    const columnDifference = differenceColumns(left, right);
    const result = affineSystem(columnDifference);
    stats[result]++;
    assert.notEqual(result, "survivors", `${first} vs ${leaves}`);
    if (leanPath && result === "latticeEmpty") {
      integerCases.push(leanSystem(integerCases.length + 1, first, leaves, columnDifference));
    }
  }
}

for (const [degree, data] of Object.entries(counters)) console.log(JSON.stringify({ degree, ...data }));
assert(Object.values(counters).every(data => data.survivors === 0));
console.log(`${independentChecks} independent full-polynomial checks, including simultaneous type lifts.`);
if (leanPath) {
  writeFileSync(leanPath, ["import Std", "", "-- Generated by check-four-five-high-min.mjs.",
    "set_option linter.unusedVariables false", "", "namespace FourFiveHighMinimumArithmetic", "",
    ...integerCases, ...integerCases.map((_, i) => `#print axioms case${i + 1}`), "",
    "end FourFiveHighMinimumArithmetic", ""].join("\n"));
}
