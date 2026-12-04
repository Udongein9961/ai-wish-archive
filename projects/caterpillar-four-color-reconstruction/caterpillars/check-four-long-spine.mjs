import assert from 'node:assert/strict';
import { pathToFileURL } from 'node:url';
import { specialization } from './coloring-polynomial.mjs';
import { addEquation, gcd, substitute } from './verify-seven-mark-energy.mjs';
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

function normalizedJetBigInt(leaves) {
  const colors = [0, 1, 2, 3];
  let state = colors.map(color => localSeries(leaves[0], color));
  for (const e of leaves.slice(1)) {
    const previous = state;
    state = colors.map(color => seriesMultiply(localSeries(e, color),
      previous.filter((_, c) => c !== color).reduce(seriesAdd)));
  }
  return state.reduce(seriesAdd);
}

const numericExponentLimit = 18;
const numericSeries = Array.from({ length: numericExponentLimit + 1 }, (_, e) =>
  [0, 1, 2, 3].flatMap(color => localSeries(e, color).flat().map(x => {
    const n = Number(x);
    assert(Number.isSafeInteger(n));
    assert.equal(BigInt(n), x);
    return n;
  })));
const localBounds = [1, 0, 0, 0];
for (const entry of numericSeries) for (let c = 0; c < 4; c++) for (let j = 1; j <= 3; j++) {
  const i = 8*c + 2*j;
  localBounds[j] = Math.max(localBounds[j], Math.abs(entry[i]) + Math.abs(entry[i+1]));
}
let numericLengthLimit = 1, stateBounds = localBounds;
while (stateBounds.every(v => v < Number.MAX_SAFE_INTEGER / 64)) {
  const next = stateBounds.map((_, k) =>
    3 * localBounds.slice(0, k+1).reduce((sum, n, i) => sum + n*stateBounds[k-i], 0));
  if (next.some(v => v >= Number.MAX_SAFE_INTEGER / 64)) break;
  stateBounds = next;
  numericLengthLimit++;
}

// The bounds above use complex absolute values, with every constant local
// value zero or of norm one. Each basis coordinate has magnitude at most twice
// the complex norm. Even the unreduced coordinate products and partial sums
// are then inside the exact integer range at the accepted lengths.
function normalizedJet(leaves) {
  if (leaves.length > numericLengthLimit || leaves.some(e => e < 0 || e > numericExponentLimit))
    return normalizedJetBigInt(leaves);
  let current = Float64Array.from(numericSeries[leaves[0]]);
  let next = new Float64Array(32);
  const sum = new Float64Array(8);
  const sumColors = () => {
    for (let j = 0; j < 8; j++) sum[j] = current[j] + current[j+8] + current[j+16] + current[j+24];
  };
  for (const e of leaves.slice(1)) {
    sumColors();
    next.fill(0);
    const local = numericSeries[e];
    for (let c = 0; c < 32; c += 8) for (let j = 0; j < 8; j += 2) {
      const a = local[c+j], b = local[c+j+1];
      if (a === 0 && b === 0) continue;
      for (let k = 0; j+k < 8; k += 2) {
        const x = sum[k] - current[c+k], y = sum[k+1] - current[c+k+1];
        const i = c+j+k, product = b*y;
        next[i] += a*x - product;
        next[i+1] += a*y + b*x - product;
      }
    }
    [current, next] = [next, current];
  }
  sumColors();
  return Array.from({ length: 4 }, (_, j) => [BigInt(sum[2*j]), BigInt(sum[2*j+1])]);
}

const cubicPhases = [[1,0],[1,1],[0,1],[-1,0],[-1,-1],[0,-1]];

// At the cubic root, the two exceptional colors have equal weight at a bare
// site and both have weight zero at a positive-leaf site.
function normalizedCubicConstant(leaves) {
  assert(leaves.length <= 30);
  let z0 = leaves[0] ? 0 : 2, z1 = 0;
  let b0 = 0, b1 = 1;
  let [c0, c1] = cubicPhases[(leaves[0] + 4) % 6];
  for (let i = 1; i < leaves.length; i++) {
    const e = leaves[i], [r, s] = cubicPhases[(e + 4) % 6];
    const u = z0 + b0, v = z1 + b1;
    const nextZ0 = e ? 0 : z0 + 2 * (b0 + c0);
    const nextZ1 = e ? 0 : z1 + 2 * (b1 + c1);
    b0 = -z1 - c1;
    b1 = z0 + c0 - z1 - c1;
    c0 = r * u - s * v;
    c1 = r * v + s * u - s * v;
    z0 = nextZ0;
    z1 = nextZ1;
  }
  return [z0 + b0 + c0, z1 + b1 + c1];
}

function leadingTerms(leaves) {
  let states;
  for (const e of leaves) {
    const previous = states;
    states = [0, 1, 2, 3].map(color => {
      const degree = color === 0 ? e : color;
      const next = color === 1 ? 0 : e;
      if (!previous) return [degree, 1, next];
      const [minimum, a, b] = leadingSum(previous.filter((_, c) => c !== color));
      return [minimum + degree, a, b + a * next];
    });
  }
  return leadingSum(states);
}

function leadingSum(terms) {
  const degree = Math.min(...terms.map(([d]) => d));
  let first = 0, next = 0;
  for (const [d, a, b] of terms) {
    if (d === degree) { first += a; next += b; }
    else if (d === degree + 1) next += a;
  }
  return [degree, first, next];
}

const order = leaves => leaves.reduce((sum, e) => sum + e, leaves.length);
const scaleSeriesByLength = new Map();
function atMinusOneDivFour(leaves, N) {
  if (N % 2 !== 0) return 0;
  let prefix = 0, trivial = 0;
  for (const e of leaves.slice(0, -1)) {
    prefix += e + 1;
    if (prefix % 2 === 0) trivial++;
  }
  return (-1) ** (N - 1 - trivial) * 3 ** trivial;
}

function features(leaves, length, leadingData = leadingTerms(leaves)) {
  const N = order(leaves);
  const [minimum, leading, next] = leadingData;
  const difference = length - leaves.length;
  if (!scaleSeriesByLength.has(difference)) scaleSeriesByLength.set(difference, seriesPower(loads[1], difference));
  const jet = difference ? seriesMultiply(scaleSeriesByLength.get(difference), normalizedJet(leaves)) : normalizedJet(leaves);
  return {
    minimum,
    key: [N % 6, minimum, leading, atMinusOneDivFour(leaves, N), ...jet.slice(0, 2).flat()].join(),
    affine: [BigInt(N), BigInt(next), ...jet.slice(2).flat()],
    constant: jet[0],
  };
}

// At these two points, a positive leaf exponent has period six modulo seven.
const fieldFactors = [2, 3].map(point => {
  const colors = [0, 1, 2, 3].map(c => point ** c % 7);
  const total = colors.reduce((a, b) => a + b, 0);
  return Array.from({ length: 7 }, (_, e) => colors.map(c => {
    const leaf = (total - c) % 7;
    return e === 0 ? c : c * (leaf === 0 ? 0 : leaf ** (e % 6)) % 7;
  }));
});

function fieldValues(leaves) {
  return fieldFactors.map(factors => {
    const at = e => factors[e === 0 ? 0 : 1 + (e - 1) % 6];
    let state = at(leaves[0]);
    for (const e of leaves.slice(1)) {
      const total = state[0] + state[1] + state[2] + state[3];
      state = at(e).map((factor, c) => (total - state[c]) * factor % 7);
    }
    return (state[0] + state[1] + state[2] + state[3]) % 7;
  });
}

function modularKey(leaves, [minimum, leading, next]) {
  const N = order(leaves);
  return [N % 6, minimum, leading, next % 6, atMinusOneDivFour(leaves, N), ...fieldValues(leaves)].join();
}

function periodicFingerprint(points, cutoff, period = 6) {
  const tables = points.map(([modulus, q]) => {
    const colors = [0, 1, 2, 3].map(c => q**c % modulus);
    const total = colors.reduce((sum, c) => sum + c, 0);
    const power = (x, e) => {
      let value = 1;
      for (let i = 0; i < e; i++) value = value*x % modulus;
      return value;
    };
    const factors = colors.map(c => (total - c) % modulus);
    for (const f of factors) assert.equal(power(f, cutoff + period), power(f, cutoff));
    const entries = Array.from({ length: cutoff + period }, (_, e) =>
      factors.map((f, c) => colors[c]*power(f, e) % modulus));
    return { modulus, entries };
  });
  return leaves => tables.map(({ modulus, entries }) => {
    let a = 0, b = 0, c = 0, d = 0;
    [a, b, c, d] = entries[leaves[0]];
    for (let i = 1; i < leaves.length; i++) {
      const [w, x, y, z] = entries[leaves[i]];
      const sum = a + b + c + d;
      [a, b, c, d] = [w*(sum-a) % modulus, x*(sum-b) % modulus,
        y*(sum-c) % modulus, z*(sum-d) % modulus];
    }
    return (a + b + c + d) % modulus;
  }).join();
}

function lexicographic(left, right) {
  for (let i = 0; i < left.length; i++) if (left[i] !== right[i]) return left[i] - right[i];
  return 0;
}
function canonical(leaves) {
  const reverse = leaves.toReversed();
  return lexicographic(leaves, reverse) <= 0 ? leaves : reverse;
}

function representativeKey(leaves, base) {
  if (base ** leaves.length > Number.MAX_SAFE_INTEGER) return leaves.join();
  return leaves.reduce((key, digit) => key * base + digit, 0);
}

function lowTemplates(length, maximum) {
  const types = new Map();
  function visit(position, previous, degree, leaves) {
    if (position === length) {
      const type = canonical(leaves);
      types.set(type.join(), type);
      return;
    }
    for (let color = 1; color <= 3; color++) {
      if (color !== previous && degree + color <= maximum) visit(position + 1, color, degree + color, [...leaves, -1]);
    }
    if (previous !== 0) {
      const end = position === 0 || position === length - 1;
      for (let e = Number(end); degree + e <= maximum; e++) visit(position + 1, 0, degree + e, [...leaves, e]);
    }
  }
  visit(0, -1, 0, []);
  return [...types.values()];
}

function* representatives(type, cutoff, prefix = [], clipped = false) {
  const i = prefix.length;
  if (i === type.length) {
    yield prefix;
  } else if (type[i] >= 0) {
    assert(type[i] < cutoff);
    yield* representatives(type, cutoff, [...prefix, type[i]], clipped);
  } else {
    const end = i === 0 || i === type.length - 1;
    const least = type[i] === -2 ? cutoff : Number(end);
    const greatest = clipped ? cutoff : cutoff + 5;
    for (let e = least; e <= greatest; e++) yield* representatives(type, cutoff, [...prefix, e], clipped);
  }
}

function* compactRepresentatives(templates, cutoff, accept, canCompete) {
  const seen = new Set();
  for (const type of templates) for (const rep of representatives(type, cutoff, [], true)) {
    const base = canonical(rep);
    const key = representativeKey(base, cutoff + 1);
    if (seen.has(key)) continue;
    seen.add(key);
    const low = leadingTerms(base);
    if (!accept(low)) continue;
    const sites = base.flatMap((v, i) => v === cutoff ? [i] : []);
    const slopes = sites.map(i => {
      const raised = leadingTerms(base.with(i, cutoff + 1));
      assert.deepEqual(raised.slice(0, 2), low.slice(0, 2));
      return raised[2] - low[2];
    });
    if (canCompete && !canCompete(base, low, sites, slopes)) continue;
    const palindromic = base.every((n, i) => n === base[base.length - 1 - i]);
    const current = base.slice();
    function* expand(j, next) {
      if (j === sites.length) {
        const leading = [low[0], low[1], next];
        if ((!palindromic || lexicographic(current, current.toReversed()) <= 0) &&
            (!canCompete || canCompete(current, leading, sites, slopes)))
          yield [current.slice(), leading];
        return;
      }
      for (let v = 0; v < 6; v++) {
        current[sites[j]] = cutoff + v;
        yield* expand(j + 1, next + v*slopes[j]);
      }
    }
    yield* expand(0, low[2]);
  }
}

function affineColumns(leaves, length, data, cutoff) {
  const increments = leaves.flatMap((e, i) => {
    if (e < cutoff) return [];
    const shifted = leaves.slice();
    shifted[i] += 6;
    return [features(shifted, length).affine.map((x, j) => x - data.affine[j])];
  });
  return [data.affine, increments];
}

function rationalSystem(A, B) {
  const columns = [A[0].map((x, i) => x - B[0][i]), ...A[1], ...B[1].map(row => row.map(x => -x))];
  let rows = [];
  for (let i = 0; i < columns[0].length; i++) {
    const form = columns.map(column => column[i]);
    if (substitute(rows, form, 1n).exponent.every(x => x === 0n)) continue;
    rows = addEquation(rows, form);
    if (!rows) return ['inconsistent'];
  }
  for (let i = 1; i < columns.length; i++) {
    const coordinate = columns.map((_, j) => j === i ? 1n : 0n);
    const { exponent, denominator } = substitute(rows, coordinate, 1n);
    if (exponent[0] < 0n && exponent.slice(1).every(x => x <= 0n)) return ['negative'];
    if (exponent[0] % denominator !== 0n && exponent.slice(1).every(x => x === 0n)) return ['noninteger'];
  }
  return ['survived', rows, columns.length - 1];
}

function bezout(a, b) {
  if (b === 0n) return [a < 0n ? -a : a, a < 0n ? -1n : 1n, 0n];
  const [g, x, y] = bezout(b, a % b);
  return [g, y, x - a / b * y];
}

function integerLattice(rows, count) {
  let basis = Array.from({ length: count }, (_, i) =>
    Array.from({ length: count + 1 }, (_, j) => j === i + 1 ? 1n : 0n));
  let dimension = count;
  for (const [, equation] of rows) {
    const form = expand(equation);
    const first = form.findIndex((x, i) => i > 0 && x !== 0n);
    if (first < 0) {
      if (form[0] !== 0n) return null;
      continue;
    }
    if (first > 1) {
      [form[1], form[first]] = [form[first], form[1]];
      for (const row of basis) [row[1], row[first]] = [row[first], row[1]];
    }
    for (let j = 2; j <= dimension; j++) {
      const a = form[1], b = form[j];
      if (b === 0n) continue;
      const [g, u, v] = bezout(a, b);
      // The columns (u,v) and (-b/g,a/g) have determinant one.
      assert.equal(u * a + v * b, g);
      for (const row of basis) {
        const x = row[1], y = row[j];
        row[1] = u * x + v * y;
        row[j] = (-b / g) * x + (a / g) * y;
      }
      form[1] = g;
      form[j] = 0n;
    }
    if (form[0] % form[1] !== 0n) return null;
    const fixed = -form[0] / form[1];
    basis = basis.map(row => [row[0] + row[1] * fixed, ...row.slice(2)]);
    dimension--;
  }
  for (const [, equation] of rows) assert(expand(equation).every(x => x === 0n));
  return { basis, dimension };

  function expand(equation) {
    const form = Array(dimension + 1).fill(0n);
    form[0] = equation[0];
    for (let i = 0; i < count; i++) for (let j = 0; j <= dimension; j++) {
      form[j] += equation[i + 1] * basis[i][j];
    }
    return form;
  }
}

function leafForms(left, right, { basis, dimension }, cutoff) {
  let index = 0;
  const out = [left, right].map(leaves => leaves.map(e => {
    const form = e < cutoff ? Array(dimension + 1).fill(0n) : basis[index++].map(x => 6n * x);
    form[0] += BigInt(e);
    return form;
  }));
  assert.equal(index, basis.length);
  return out;
}

function evaluate(form, values) {
  return values.reduce((sum, x, i) => sum + x * form[i + 1], form[0]);
}

function varianceDistance(leaves, length) {
  let sum = 0n;
  for (const [i, x] of leaves.entries()) for (const [j, y] of leaves.entries()) {
    const gap = Math.abs(i - j);
    sum += (x - 3n) * (y - 3n) * (gap % 2 ? -1n : 1n) * 3n ** BigInt(length - 1 - gap);
  }
  return sum;
}

function varianceDifference(left, right) {
  return 8n * BigInt(right.length - left.length) * 3n ** BigInt(right.length - 1) +
    varianceDistance(left, right.length) - varianceDistance(right, right.length);
}

// The coefficients of the ordinary Taylor jets at -1 and i, with Gaussian integers.
const gaussian = [[1n, 0n], [0n, 1n], [-1n, 0n], [0n, -1n]];
const gaussianTimes = ([a, b], [c, d]) => [a * c - b * d, a * d + b * c];
const scalePair = ([a, b], n) => [a * n, b * n];
const addJet = (a, b) => a.map((x, i) => add(x, b[i]));
function multiplyJet(a, b) {
  return a.map((_, i) => a.slice(0, i + 1).reduce((sum, x, j) => add(sum, gaussianTimes(x, b[i - j])), zero));
}

function smallRootData(step) {
  const power = exponent => gaussian[(step * exponent % 4 + 4) % 4];
  const color = [0, 1, 2, 3].map(c => [power(c), scalePair(power(c - 1), BigInt(c)),
    scalePair(power(c - 2), BigInt(c * (c - 1) / 2))]);
  const leaves = color.map((_, c) => color.filter((_, j) => j !== c).reduce(addJet));
  const factors = leaves.map(([root, first, second]) => {
    const index = gaussian.findIndex(([a, b]) => a === root[0] && b === root[1]);
    assert(index >= 0);
    const inverse = [root[0], -root[1]];
    return [index, gaussianTimes(first, inverse), gaussianTimes(second, inverse)];
  });
  return { power, color, factors };
}

const roots = [smallRootData(2), smallRootData(1)];
function signedJet(leaves, { color, factors }) {
  let state;
  for (const e of leaves) {
    const previous = state;
    const residue = Number((e % 4n + 4n) % 4n);
    state = color.map((c, i) => {
      const [index, first, second] = factors[i];
      const phase = gaussian[index * residue % 4];
      const local = multiplyJet(c, [gaussian[0], scalePair(first, e),
        add(scalePair(second, e), scalePair(gaussianTimes(first, first), e * (e - 1n) / 2n))]
        .map(x => gaussianTimes(phase, x)));
      return previous ? multiplyJet(local, previous.filter((_, j) => j !== i).reduce(addJet)) : local;
    });
  }
  return state.reduce(addJet).flat();
}

function quadraticCoefficients(values, dimension) {
  const atOrigin = values(Array(dimension).fill(0n));
  const polys = atOrigin.map(c => {
    const a = Array.from({ length: dimension + 1 }, () => Array(dimension + 1).fill(0n));
    a[0][0] = c;
    return a;
  });
  const unit = (i, scale = 1n) => Array.from({ length: dimension }, (_, j) => j === i ? scale : 0n);
  const first = Array.from({ length: dimension }, (_, i) => values(unit(i)));
  for (let i = 0; i < dimension; i++) {
    const twice = values(unit(i, 2n));
    for (const [k, poly] of polys.entries()) {
      const secondDifference = twice[k] - 2n * first[i][k] + atOrigin[k];
      assert.equal(secondDifference % 2n, 0n);
      poly[i + 1][i + 1] = secondDifference / 2n;
      poly[0][i + 1] = first[i][k] - atOrigin[k] - poly[i + 1][i + 1];
    }
    for (let j = i + 1; j < dimension; j++) {
      const shared = values(unit(i).map((x, k) => x + unit(j)[k]));
      for (const [k, poly] of polys.entries()) poly[i + 1][j + 1] = shared[k] - first[i][k] - first[j][k] + atOrigin[k];
    }
  }
  const sample = Array.from({ length: dimension }, (_, i) => BigInt(i + 1));
  const homogeneous = [1n, ...sample];
  assert.deepEqual(values(sample), polys.map(poly => poly.reduce((sum, row, i) =>
    sum + row.reduce((line, c, j) => line + c * homogeneous[i] * homogeneous[j], 0n), 0n)));
  return polys.flatMap(poly => {
    const divisor = poly.flat().reduce(gcd, 0n);
    return divisor === 0n ? [] : [poly.map(row => row.map(c => c / divisor))];
  });
}

const moduli = [2, 3, 4, 5, 7, 8, 9, 11, 13];
function permitsResidue(polys, modulus, dimension) {
  const m = BigInt(modulus);
  const reduced = polys.map(poly => poly.map(row => row.map(c => Number((c % m + m) % m))));
  const values = [1, ...Array(dimension).fill(0)];
  function visit(i) {
    if (i > dimension) return reduced.every(poly => poly.reduce((sum, row, j) =>
      sum + row.reduce((line, c, k) => line + c * values[j] * values[k], 0), 0) % modulus === 0);
    for (let x = 0; x < modulus; x++) {
      values[i] = x;
      if (visit(i + 1)) return true;
    }
    return false;
  }
  return visit(1);
}

function compareLattice(left, right, chart, stats, cutoff) {
  const [A, B] = leafForms(left, right, chart, cutoff), { dimension } = chart;
  function valuesAt(params, jets) {
    const X = A.map(x => evaluate(x, params)), Y = B.map(y => evaluate(y, params));
    const variance = varianceDifference(X, Y);
    if (!jets) return [variance];
    return [variance, ...roots.flatMap(root => {
      const a = signedJet(X, root), b = signedJet(Y, root);
      return a.map((value, i) => value - b[i]);
    })];
  }
  const variance = quadraticCoefficients(params => valuesAt(params, false), dimension);
  if (moduli.some(modulus => !permitsResidue(variance, modulus, dimension))) {
    stats.varianceModular++;
    return;
  }
  stats.signedLattices++;
  for (let mask = 0; mask < 2 ** dimension; mask++) {
    const parity = Array.from({ length: dimension }, (_, i) => BigInt(mask >> i & 1));
    const both = quadraticCoefficients(params => valuesAt(params.map((x, i) => 2n * x + parity[i]), true), dimension);
    assert(moduli.some(modulus => !permitsResidue(both, modulus, dimension)),
      `No exclusion for ${left} versus ${right}, parity ${parity}`);
    stats.signedModular++;
  }
}

function independentChecks(templates) {
  const cases = [[1, 0, 1, 3], [4, 1, 6, 8], [3, 5, 9, 6], [2, 2, 2, 2]];
  for (const type of templates) for (const fill of [1, 6]) cases.push(type.map(e => e < 0 ? fill : e));
  for (const leaves of cases) {
    const row = specialization(leaves.map(e => e + 1));
    const degree = row.findIndex(x => x !== 0n);
    const [expected, first, next] = leadingTerms(leaves);
    assert.equal(degree, expected);
    assert.deepEqual(row.slice(degree, degree + 2), [BigInt(first), BigInt(next)]);
    assert.deepEqual(fieldValues(leaves), [2n, 3n].map(q0 => Number(
      row.reduceRight((value, coefficient) => (q0 * value + coefficient) % 7n, 0n))));
    const jet = row.reduceRight((state, c) => seriesAdd(seriesMultiply(state, q), constant([c, 0n])), constant(zero));
    const sum = leaves.reduce((s, e) => s + e, 0);
    const normalized = normalizedJet(leaves);
    assert.deepEqual(normalized, normalizedJetBigInt(leaves));
    assert.deepEqual(seriesMultiply(normalized, seriesPower(loads[1], sum)), jet);
    assert.deepEqual(normalizedCubicConstant(leaves).map(BigInt), normalized[0]);
    const N = order(leaves), count = row.reduce((s, c) => s + c, 0n);
    const second = row.reduce((s, c, j) => s + c * BigInt(2 * j - 3 * N) ** 2n, 0n);
    const scale = 3n ** BigInt(leaves.length - 1);
    assert.equal(9n * scale * second, 5n * count * (8n * BigInt(sum) * scale + varianceDistance(leaves.map(BigInt), leaves.length)));
    const m = row.reduceRight((s, c) => c - s, 0n);
    assert.equal(m, 4n * BigInt(atMinusOneDivFour(leaves, N)));
    for (const root of roots) {
      const qShifted = [root.power(1), gaussian[0], zero];
      const direct = row.reduceRight((state, c) =>
        addJet(multiplyJet(state, qShifted), [[c, 0n], zero, zero]), [zero, zero, zero]);
      assert.deepEqual(signedJet(leaves.map(BigInt), root), direct.flat());
    }
  }
  return cases.length;
}

function verify(length, { shorterLength = 4, minimum = Math.floor(length / 2) + 1, maximum = 6,
  cutoff = 5, refineKey = false, onAffine, onLattice, shortTemplates, longTemplates, leadingCoefficient,
  leadingCoefficientRange, compactLong = false, canCompete, extraPeriodicKey, onProgress } = {}) {
  const short = new Map(), templates = longTemplates ?? lowTemplates(length, maximum);
  const stats = { length, templates: templates.length, shorterTypes: 0, longerTypes: 0, affineComparisons: 0,
    inconsistent: 0, negative: 0, noninteger: 0, lattice: 0, varianceModular: 0, signedLattices: 0, signedModular: 0 };
  const shortPatterns = shortTemplates ?? (shorterLength === 4 ?
    [Array(shorterLength).fill(-1)] : lowTemplates(shorterLength, maximum));
  const seenShort = new Set(), modularKeys = new Set(), extendedKeys = new Set();
  const accept = ([degree, first]) => degree >= minimum && degree <= maximum &&
    (leadingCoefficient === undefined || first === leadingCoefficient) &&
    (leadingCoefficientRange === undefined ||
      (first >= leadingCoefficientRange[0] && first <= leadingCoefficientRange[1]));
  function matchingKey(data, modular) {
    if (!refineKey) return data.key;
    // In a mod-six type, a change R^e -> R^(e+6) is divisible by six through x^3.
    const residues = data.affine.slice(2).map(x => (x % 6n + 6n) % 6n);
    return [data.key, modular, ...residues].join();
  }
  for (const type of shortPatterns) for (const rep of representatives(type, cutoff)) {
    const leaves = canonical(rep), key = representativeKey(leaves, cutoff + 6);
    if (seenShort.has(key)) continue;
    seenShort.add(key);
    const low = leadingTerms(leaves);
    if (!accept(low)) continue;
    const modular = refineKey ? modularKey(leaves, low) : '';
    const data = features(leaves, length, low);
    const prekey = compactLong ? modular + '|' + data.constant.join() : modular;
    const extra = extraPeriodicKey ? extraPeriodicKey(leaves) : '';
    const comparisonKey = matchingKey(data, modular + '|' + extra);
    modularKeys.add(prekey);
    if (extraPeriodicKey) extendedKeys.add(prekey + '|' + extra);
    const bucket = short.get(comparisonKey) ?? [];
    bucket.push({ leaves, data });
    short.set(comparisonKey, bucket);
    stats.shorterTypes++;
  }
  onProgress?.('short', { ...stats });
  function* ordinaryRepresentatives() {
    const seen = new Set();
    for (const type of templates) for (const rep of representatives(type, cutoff)) {
      const leaves = canonical(rep), key = representativeKey(leaves, cutoff + 6);
      if (seen.has(key)) continue;
      seen.add(key);
      const low = leadingTerms(leaves);
      if (accept(low)) yield [leaves, low];
    }
  }
  // A compact run requires that clipping fixes the leading words and that
  // the next coefficient is affine in the free leaf counts.
  const longer = compactLong ? compactRepresentatives(templates, cutoff, accept, canCompete) : ordinaryRepresentatives();
  for (const [leaves, low] of longer) {
    stats.longerTypes++;
    if (onProgress && stats.longerTypes % 1000000 === 0) onProgress('long', { ...stats });
    const modular = refineKey ? modularKey(leaves, low) : '';
    const prekey = compactLong ? modular + '|' + normalizedCubicConstant(leaves).join() : modular;
    if (!modularKeys.has(prekey)) continue;
    const extra = extraPeriodicKey ? extraPeriodicKey(leaves) : '';
    if (extraPeriodicKey && !extendedKeys.has(prekey + '|' + extra)) continue;
    const data = features(leaves, length, low), candidates = short.get(matchingKey(data, modular + '|' + extra));
    if (!candidates) continue;
    const rhs = affineColumns(leaves, length, data, cutoff);
    for (const candidate of candidates) {
      const first = candidate.leaves;
      const lhs = candidate.columns ??= affineColumns(first, length, candidate.data, cutoff);
      stats.affineComparisons++;
      onAffine?.(first, leaves, lhs, rhs);
      const [result, rows, count] = rationalSystem(lhs, rhs);
      if (result !== 'survived') { stats[result]++; continue; }
      const chart = integerLattice(rows, count);
      if (!chart) stats.lattice++;
      else if (onLattice) onLattice(first, leaves, chart, leafForms(first, leaves, chart, cutoff));
      else compareLattice(first, leaves, chart, stats, cutoff);
    }
  }
  return { ...stats, independentChecks: independentChecks(templates) };
}

export { evaluate, fieldValues, integerLattice, leadingTerms, moduli, normalizedJet, periodicFingerprint, permitsResidue,
  quadraticCoefficients, rationalSystem, roots, signedJet, varianceDifference, varianceDistance, verify };

if (process.argv[1] && import.meta.url === pathToFileURL(process.argv[1]).href) {
  const lengths = process.argv.length > 2 ? process.argv.slice(2).map(Number) : [6, 7, 8, 9];
  assert(lengths.every(length => [6, 7, 8, 9].includes(length)));
  for (const length of lengths) console.log(JSON.stringify(verify(length)));
}


