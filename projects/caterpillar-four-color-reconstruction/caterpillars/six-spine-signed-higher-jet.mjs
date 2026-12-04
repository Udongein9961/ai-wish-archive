import assert from 'node:assert/strict';
import { evaluate, varianceDifference } from './check-four-long-spine.mjs';
import { gcd } from './verify-seven-mark-energy.mjs';

const order = 4;
const zero = [0n, 0n], one = [1n, 0n];
const powersI = [one, [0n, 1n], [-1n, 0n], [0n, -1n]];
const add = ([a, b], [c, d]) => [a + c, b + d];
const mul = ([a, b], [c, d]) => [a*c - b*d, a*d + b*c];
const scale = (k, [a, b]) => [k*a, k*b];
const constant = a => [a, ...Array(order).fill(zero)];
const plus = (a, b) => a.map((z, i) => add(z, b[i]));
const product = (a, b) => a.map((_, k) =>
  a.slice(0, k + 1).reduce((sum, v, i) => add(sum, mul(v, b[k-i])), zero));
const shortPower = (n, j) => powersI[Number(((BigInt(n)*j) % 4n + 4n) % 4n)];

function localData(rootIndex) {
  const q = [powersI[rootIndex], one, zero, zero, zero];
  const colors = [constant(one)];
  for (let i = 1; i < 4; i++) colors.push(product(colors.at(-1), q));
  return colors.map((c, i) => {
    const leaf = colors.filter((_, j) => j !== i).reduce(plus);
    const phase = powersI.findIndex(([a, b]) => a === leaf[0][0] && b === leaf[0][1]);
    assert(phase !== -1);
    const inverse = powersI[(4-phase) % 4];
    const ratioMinusOne = [zero, ...leaf.slice(1).map(v => mul(v, inverse))];
    const basis = [c];
    for (let j = 1; j <= order; j++) basis.push(product(basis.at(-1), ratioMinusOne));
    return { phase, basis };
  });
}

const data = [null, localData(1), localData(2)];

// Coefficients of P(q0+t) in Gaussian integers, with q0=i or -1.
// Fixed exponent residues give polynomials of the indicated degree even
// when the affine chart is evaluated outside the physical leaf range.
export function signedFourthSeries(leaves, rootIndex) {
  const site = data[rootIndex];
  assert(site);
  let state;
  for (const e of leaves) {
    const binomials = [1n];
    for (let j = 1; j <= order; j++) binomials.push(binomials.at(-1) * (e-BigInt(j-1)) / BigInt(j));
    const local = site.map(({ phase, basis }) => {
      const unit = shortPower(phase, e);
      const series = basis.map((row, j) => row.map(z => scale(binomials[j], z))).reduce(plus);
      return series.map(z => mul(unit, z));
    });
    const previous = state;
    state = local.map((s, i) => previous
      ? product(s, previous.filter((_, j) => j !== i).reduce(plus)) : s);
  }
  return state.reduce(plus);
}

function* compositions(total, dimension, prefix = []) {
  if (dimension === 1) {
    yield [...prefix, total];
    return;
  }
  for (let j = 0; j <= total; j++) yield* compositions(total - j, dimension - 1, [...prefix, j]);
}

const choose = [[1], [1, 1], [1, 2, 1], [1, 3, 3, 1], [1, 4, 6, 4, 1]];
const falling = [[1n], [0n, 1n], [0n, -1n, 1n], [0n, 2n, -3n, 1n], [0n, -6n, 11n, -6n, 1n]];
const factorial = [1n, 1n, 2n, 6n, 24n];
const degreeOf = powers => powers.reduce((s, p) => s + p, 0);

function coefficientRows(dimension, stats) {
  const newton = [];
  for (let degree = 0; degree <= order; degree++) for (const powers of compositions(degree, dimension)) {
    const values = stats(powers.map(BigInt));
    for (const { exponents, values: lower } of newton) {
      const amount = exponents.reduce((c, p, j) => c * (choose[powers[j]][p] ?? 0), 1);
      if (amount === 0) continue;
      for (let j = 0; j < values.length; j++) values[j] -= BigInt(amount) * lower[j];
    }
    newton.push({ exponents: powers, values });
  }
  const polynomials = newton[0].values.map(() => new Map());
  for (const { exponents, values } of newton) {
    // 24 / product(alpha_i!) is integral for total degree at most four.
    const factor = 24n / exponents.reduce((p, e) => p * factorial[e], 1n);
    function expand(i, powers, c) {
      if (i === dimension) {
        const key = powers.join();
        for (const [j, v] of values.entries()) if (v !== 0n) {
          const term = polynomials[j].get(key) ?? { powers, coefficient: 0n };
          term.coefficient += c * v;
          polynomials[j].set(key, term);
        }
        return;
      }
      for (const [power, v] of falling[exponents[i]].entries()) {
        if (v !== 0n) expand(i + 1, [...powers, power], c * v);
      }
    }
    if (values.some(n => n !== 0n)) expand(0, [], factor);
  }
  return polynomials.map(p => [...p.values()].filter(r => r.coefficient !== 0n)).filter(p => p.length > 0);
}

function primitive(row) {
  let divisor = 0n;
  for (const v of row) {
    divisor = gcd(divisor, v);
    if (divisor === 1n) return row;
  }
  return divisor === 0n ? row : row.map(x => x / divisor);
}

// All returned affine forms must vanish for a polynomial equality. Only
// low-dimensional charts are attempted. The optional quadratics are stored
// on the upper triangle, with index zero denoting the constant coordinate.
export function signedFourthAffineConsequences(left, right, quadratics = []) {
  const dimension = left[0].length - 1;
  if (dimension < 1 || dimension > 4) return [];
  assert([...left, ...right].every(row => row.length === dimension + 1 && row.slice(1).every(v => v % 4n === 0n)));
  const maxDegree = 5;
  const columns = Array.from({ length: maxDegree + 1 }, (_, j) =>
    [...compositions(maxDegree - j, dimension)]).flat();
  const index = new Map(columns.map((powers, j) => [powers.join(), j]));
  const zeros = () => Array(columns.length).fill(0n);
  const unit = (i, n) => Array.from({ length: dimension }, (_, j) => i === j ? n : 0);

  const polynomials = coefficientRows(dimension, parameters => {
    const x = left.map(row => evaluate(row, parameters)), y = right.map(row => evaluate(row, parameters));
    const result = [varianceDifference(x, y)];
    for (const q of [1, 2]) {
      const A = signedFourthSeries(x, q), B = signedFourthSeries(y, q);
      for (let j = 2; j <= order; j++) {
        result.push(A[j][0] - B[j][0], A[j][1] - B[j][1]);
      }
    }
    return result;
  });
  for (const poly of quadratics) {
    const terms = [];
    for (const [i, row] of poly.entries()) for (let j = i; j < row.length; j++) {
      if (row[j] === 0n) continue;
      const powers = unit(i-1, 1).map((v, k) => v + (k === j-1 ? 1 : 0));
      terms.push({ powers, coefficient: row[j] });
    }
    if (terms.length > 0) polynomials.push(terms);
  }

  const echelon = Array(columns.length).fill(null);
  function reduce(input, insert) {
    let row = input;
    for (let j = 0; j < row.length; j++) {
      if (row[j] === 0n) continue;
      const pivot = echelon[j];
      if (!pivot) {
        if (insert) echelon[j] = primitive(row);
        return false;
      }
      const a = pivot[j], b = row[j];
      row = primitive(row.map((x, k) => a * x - b * pivot[k]));
    }
    return true;
  }
  for (const polynomial of polynomials) {
    const degree = Math.max(...polynomial.map(({ powers }) => degreeOf(powers)));
    for (let d = 0; d <= maxDegree - degree; d++) for (const multiplier of compositions(d, dimension)) {
      const row = zeros();
      for (const { powers, coefficient } of polynomial) {
        const shifted = powers.map((n, i) => n + multiplier[i]);
        row[index.get(shifted.join())] = coefficient;
      }
      reduce(row, true);
    }
  }

  const basis = Array.from({ length: dimension + 1 }, (_, i) => index.get(unit(i-1, 1).join()));
  const linear = echelon.flatMap((row, j) => row && degreeOf(columns[j]) <= 1 ? [basis.map(k => row[k])] : []);
  for (let i = 0; i < dimension; i++) {
    const square = zeros();
    square[index.get(unit(i, 2).join())] = 1n;
    if (reduce(square, false)) linear.push(Array.from({ length: dimension + 1 }, (_, j) => j === i+1 ? 1n : 0n));
  }
  return linear;
}
