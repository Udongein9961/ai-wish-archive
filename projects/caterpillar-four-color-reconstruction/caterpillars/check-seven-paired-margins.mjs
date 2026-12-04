import assert from 'node:assert/strict';

// Each array represents its coefficients of P and Q.
const X = [[0, 0], [1, 0], [5, 0], [0, 1], [1, 1], [3, 1], [6, 1]];
const Y = [[0, 0], [1, 0], [3, 0], [6, 0], [1, 1], [2, 1], [6, 1]];
const scale = ([a, b], k) => [a * k, b * k];
const add = ([a, b], [c, d]) => [a + c, b + d];
const minus = (x, y) => add(x, scale(y, -1));
const at = ([a, b], [n, d]) => a * d + b * n;

function positiveThroughout(form, left, right) {
  const lower = at(form, left);
  if (!right) return lower >= 0 && form[1] >= 0 && (lower > 0 || form[1] > 0);
  const upper = at(form, right);
  return lower >= 0 && upper >= 0 && (lower > 0 || upper > 0);
}

function heights(coords, sample, checkOrder) {
  const ordered = coords.toSorted((x, y) => at(minus(x, y), sample));
  const gaps = ordered.slice(1).map((point, i) => minus(point, ordered[i]));
  for (const gap of gaps) assert(checkOrder(gap));
  const row = [add(add(gaps[1], gaps[3]), gaps[5])];
  for (const [i, gap] of gaps.entries()) row.push(add(row.at(-1), scale(gap, i % 2 === 0 ? 1 : -1)));
  return row;
}

function terms(hx, hy, weight) {
  const rows = [hx, hy].flatMap((h, j) => h.map((exponent, i) => ({
    exponent, coefficient: (j === 0 ? 1 : -1) * weight(i),
  })));
  return merge(rows);
}

function merge(rows) {
  const merged = new Map();
  for (const { exponent, coefficient } of rows) {
    const key = exponent.join(',');
    if (!merged.has(key)) merged.set(key, { exponent, coefficient: 0 });
    merged.get(key).coefficient += coefficient;
  }
  return [...merged.values()].filter(row => row.coefficient !== 0);
}

function verifyLeading(list, exponent, coefficient, strict) {
  const leading = list.find(row => minus(row.exponent, exponent).every(entry => entry === 0));
  assert.equal(leading?.coefficient, coefficient);
  for (const row of list) {
    if (row !== leading) assert(strict(minus(exponent, row.exponent)));
  }
}

const rows = [
  { left: [-1, 2], right: [0, 1], max: [5, 2], sign: 1, end: [5, 3], endSign: -1,
    gaps: [[1, -1], [3, 5], [4, 5], [0, -1]] },
  { left: [0, 1], right: [1, 1], max: [5, 1], sign: 1, end: [5, 0], endSign: -1,
    gaps: [[1, 1], [3, 0], [4, 0], [0, 1]] },
  { left: [1, 1], right: [5, 4], max: [5, 1], sign: -1, end: [7, -2], endSign: -1,
    gaps: [[3, -1], [1, 2], [6, -2], [-2, 3]], alignment: 1 },
  { left: [5, 4], right: [2, 1], max: [5, 1], sign: -1, end: [2, 2], endSign: 1,
    gaps: [[3, -1], [1, 2], [6, -2], [-2, 3]] },
  { left: [2, 1], right: [3, 1], max: [7, 0], sign: -1, end: [6, 0], endSign: 1,
    gaps: [[1, 0], [7, -1], [4, -1], [4, 0]] },
  { left: [3, 1], right: [4, 1], max: [4, 1], sign: 1, end: [3, 1], endSign: -1,
    gaps: [[-2, 1], [4, 0], [1, 0], [1, 1]] },
  { left: [4, 1], right: [13, 3], max: [8, 0], sign: 1, end: [11, -1], endSign: -1,
    gaps: [[10, -2], [0, 1], [-3, 1], [13, -2]] },
  { left: [13, 3], right: [5, 1], max: [8, 0], sign: 1, end: [-2, 2], endSign: 1,
    gaps: [[10, -2], [0, 1], [-3, 1], [13, -2]], alignment: 2 },
  { left: [5, 1], right: [7, 1], max: [3, 1], sign: 1, end: [8, 0], endSign: 1,
    gaps: [[-5, 1], [5, 0], [2, 0], [-2, 1]], alignment: 3 },
  { left: [7, 1], right: null, max: [3, 1], sign: 1, end: [1, 1], endSign: -1,
    gaps: [[-5, 1], [5, 0], [2, 0], [-2, 1]] },
];

function lifted(list, k, offset = [0, 0]) {
  return list.map(({ exponent, coefficient }) => ({ exponent: add(exponent, offset), coefficient: k * coefficient }));
}

function residualBound(list, minimum, substitute, factor, principal, bound) {
  const normalized = new Map(list.map(row => [
    substitute(minus(row.exponent, minimum)).join(','), row.coefficient,
  ]));
  for (const [key, sign] of principal) {
    assert.equal(normalized.get(key), sign);
    normalized.delete(key);
  }
  const remaining = [...normalized].map(([key, coefficient]) => {
    const [s, u] = key.split(',').map(Number);
    assert(s >= 0 && u >= 0);
    assert.equal((s + u) % factor, 0);
    return [BigInt((s + u) / factor), BigInt(Math.abs(coefficient))];
  });
  const exponent = remaining.reduce((m, [n]) => n > m ? n : m, 0n);
  const numerator = remaining.reduce((sum, [n, c]) => sum + c * 3n ** (exponent - n), 0n);
  assert(numerator * BigInt(bound[1]) < BigInt(bound[0]) * 3n ** exponent);
}

function equalPolynomial(actual, expected) {
  const canonical = (list) => list.map(({ exponent, coefficient }) => `${exponent}:${coefficient}`).sort();
  assert.deepEqual(canonical(actual), canonical(expected));
}

for (const row of rows) {
  const { left, right, max, end, sign, endSign, gaps, alignment } = row;
  const [a, b] = left;
  const sample = right ? [a * right[1] + b * right[0], 2 * b * right[1]] : [a + b, b];
  const strict = (x) => positiveThroughout(x, left, right);
  const hx = heights(X, sample, strict);
  const hy = heights(Y, sample, strict);
  const A = terms(hx, hy, () => 1);
  const B = terms(hx, hy, i => i % 2 === 0 ? 1 : -1);
  const C = terms(hx, hy, i => Number(i === 0 || i === 6));
  verifyLeading(A, max, -sign, strict);
  verifyLeading(B, max, sign, strict);
  verifyLeading(C, end, endSign, strict);
  assert.deepEqual([hx[0], hx[6], hy[0], hy[6]].map(e => minus(max, e)), gaps);
  assert.equal((4*sign+2*endSign) % 3 === 0, Boolean(alignment));
  const margin = minus(max, end);
  const atMinusOne = merge([...lifted(A, -3), ...lifted(B, 4), ...lifted(C, 2, margin)]);
  if (alignment === 1) {
    const substitution = ([a, b]) => [4*a+5*b, a+b];
    residualBound(A, [0, 2], substitution, 1, [['0,0', -1], ['1,0', -1]], [1, 6]);
    residualBound(atMinusOne, [0, 2], substitution, 1, [['0,0', -1], ['1,0', -1]], [1, 4]);
  }
  if (alignment === 2) {
    const substitution = ([a, b]) => [3*a+13*b, a+5*b];
    residualBound(A, [8, -1], substitution, 2, [['0,0', 1], ['0,2', -1]], [1, 3]);
    residualBound(atMinusOne, [8, -1], substitution, 2, [['0,0', 1], ['0,2', -1]], [5, 6]);
  }
  if (alignment === 3) {
    const min = [-2, 1];
    const form = (coefficients, offset) => coefficients.flatMap((coefficient, i) => coefficient === 0
      ? [] : [{ exponent: add(offset, [i, 0]), coefficient }]);
    equalPolynomial(A, form([1, 1, 0, 0, -1, -1], min));
    equalPolynomial(B, form([1, 1, -2, -2, 1, 1], min));
    equalPolynomial(lifted(C, 1, margin), merge([
      ...form([1, 0, 0, -1], add(min, margin)), ...form([0, 0, -1, 0, 0, 1], min),
    ]));
  }
}

for (const [sample, expected] of [[[5, 4], -1], [[13, 3], 1], [[7, 1], 1]]) {
  const strict = (form) => at(form, sample) > 0;
  const hx = heights(X, sample, strict).map(form => [at(form, sample), 0]);
  const hy = heights(Y, sample, strict).map(form => [at(form, sample), 0]);
  assert.equal(terms(hx, hy, i => Number(i === 0 || i === 6)).length, 0);
  const B = terms(hx, hy, i => i % 2 === 0 ? 1 : -1).sort((x, y) => y.exponent[0] - x.exponent[0]);
  const A = terms(hx, hy, () => 1).sort((x, y) => y.exponent[0] - x.exponent[0]);
  assert.equal(B[0].coefficient, expected);
  assert.deepEqual(B[0].exponent, A[0].exponent);
}

const hx = heights(X, [16, 3], (form) => at(form, [16, 3]) > 0);
const hy = heights(Y, [16, 3], (form) => at(form, [16, 3]) > 0);
for (const leftY of [true, false]) {
  const endpointTerms = [
    [hx[0], 1, 1], [hx[6], 0, 1], [hy[0], Number(leftY), -1], [hy[6], Number(!leftY), -1],
  ];
  const normalized = endpointTerms.map(([form, pad, coefficient]) => {
    const [a, b] = minus(form, [-2, 1]);
    return { exponent: [a + 5*b, b + pad], coefficient };
  });
  const expected = [
    { exponent: [0, 0], coefficient: 1 }, { exponent: [5, 0], coefficient: 1 },
    { exponent: [3, leftY ? 1 : 0], coefficient: -1 },
    { exponent: [2, leftY ? -1 : 0], coefficient: -1 },
  ];
  equalPolynomial(normalized, expected);
}

console.log(`Verified ${rows.length} affine intervals, 3 isolated ratios, and the balanced-margin residual bounds.`);
