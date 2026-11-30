import assert from "node:assert/strict";
import { specialization } from "./coloring-polynomial.mjs";
import { fieldValues, evaluate, integerLattice, rationalSystem, varianceDifference, roots, signedJet,
  quadraticCoefficients, permitsResidue, moduli } from "./check-four-long-spine.mjs";
import { addEquation, gcd, primitive, substitute } from "./verify-seven-mark-energy.mjs";
import { affinePairUnitLiftingPrime, affineUnitLiftingPrime } from "./leaf-exponent-lifting.mjs";
import { chartLiftingObstruction, directionalLiftingObstruction } from "./leaf-exponent-chart-lifting.mjs";
import { refineQuadraticChart } from "./quadratic-affine-refinement.mjs";

const cutoff = 6;
const period = 12;
const colors = [0, 1, 2, 3];
const prec = 6;
const zero = [0n, 0n];
const one = [1n, 0n];
const omega = [0n, 1n];
const alpha = [1n, -1n];
const phases = [[1n, 0n], [1n, 1n], [0n, 1n], [-1n, 0n], [-1n, -1n], [0n, -1n]];
const add = ([a, b], [c, d]) => [a + c, b + d];
const scale = ([a, b], n) => [a * n, b * n];
const multiply = ([a, b], [c, d]) => [a * c - b * d, a * d + b * c - b * d];
const constant = z => [z, ...Array(prec - 1).fill(zero)];
const plus = (a, b) => a.map((x, i) => add(x, b[i]));
const binomialTwo = n => n * (n - 1n) / 2n;

function product(a, b) {
  const out = constant(zero);
  for (let i = 0; i < prec; i++) {
    if (a[i][0] === 0n && a[i][1] === 0n) continue;
    for (let j = 0; i + j < prec; j++) {
      if (b[j][0] !== 0n || b[j][1] !== 0n) out[i + j] = add(out[i + j], multiply(a[i], b[j]));
    }
  }
  return out;
}

const q = [omega, alpha, ...Array(prec - 2).fill(zero)];
const qPowers = [constant(one), q, product(q, q)];
qPowers.push(product(qPowers[2], q));
const leafFactors = colors.map(c => qPowers.filter((_, j) => j !== c).reduce(plus));
const normalized = leafFactors.map(series => series.map(value => multiply(value, [2n, 1n]).map(coordinate => {
  assert.equal(coordinate % 3n, 0n);
  return coordinate / 3n;
})));
const inverse = constant(one);
for (let i = 1; i < prec; i++) {
  for (let j = 1; j <= i; j++) inverse[i] = add(inverse[i], scale(multiply(normalized[1][j], inverse[i - j]), -1n));
}
const ratio = normalized.map(series => product(series, inverse));
assert.deepEqual(ratio[2].slice(0, 2), [phases[1], zero]);
const rDelta = ratio[2].map((x, i) => i === 0 ? zero : multiply(x, phases[5]));
const rSquared = product(rDelta, rDelta);
const local = new Map();
function localJet(e, c, free) {
  const id = `${e},${c},${free}`;
  if (local.has(id)) return local.get(id);
  let weight;
  if (c === 1) weight = qPowers[c];
  else if (c === 2) {
    const phase = phases[Number((e % 6n + 6n) % 6n)];
    const tail = rDelta.map((x, i) => i === 0 ? phase : multiply(phase,
      add(scale(x, e), scale(rSquared[i], binomialTwo(e)))));
    weight = product(qPowers[c], tail);
  } else if (free) weight = constant(zero);
  else {
    weight = qPowers[c];
    for (let i = 0n; i < e; i++) weight = product(weight, ratio[c]);
  }
  local.set(id, weight);
  return weight;
}

function cubic(leaves, free) {
  let state;
  for (const [i, e] of leaves.entries()) {
    const previous = state;
    state = colors.map(c => {
      const factor = localJet(e, c, free[i]);
      return previous ? product(factor, previous.filter((_, j) => j !== c).reduce(plus)) : factor;
    });
  }
  return state.reduce(plus).flat();
}

function addLow(series) {
  const minimum = Math.min(...series.map(x => x[0]));
  const out = [minimum, 0, 0, 0];
  for (const [d, ...coefficients] of series) {
    for (let j = d - minimum; j < 3; j++) out[j + 1] += coefficients[j + minimum - d];
  }
  return out;
}

function low(leaves) {
  let state;
  for (const e of leaves) {
    const previous = state;
    state = colors.map(c => {
      const [d, p, q, r] = previous ? addLow(previous.filter((_, j) => j !== c)) : [0, 1, 0, 0];
      const f = c === 1 ? 0 : e;
      const g = c === 2 ? 0 : e;
      return [d + (c === 0 ? e : c), p, q + p * f, r + q * f + p * (f * (f - 1) / 2 + g)];
    });
  }
  return addLow(state);
}

const words = [];
function wordsOf(prefix = []) {
  if (prefix.length === 5) words.push(prefix);
  else for (const c of colors) if (c !== prefix.at(-1)) wordsOf([...prefix, c]);
}
wordsOf();

const tenthStencils = new Map();
function tenthStencil(base) {
  const profile = base.map(e => Math.min(e, cutoff));
  const key = profile.join();
  if (!tenthStencils.has(key)) {
    tenthStencils.set(key, words.flatMap(word => {
      const degree = word.reduce((sum, c, i) => sum + (c === 0 ? profile[i] : c), 0);
      if (degree > 10) return [];
      assert(degree >= 7);
      assert(word.every((c, i) => c !== 0 || profile[i] < cutoff));
      return [{ degree, linear: word.flatMap((c, i) => c === 1 ? [] : [i]),
        quadratic: word.flatMap((c, i) => c === 2 ? [] : [i]),
        overlap: word.map(c => c === 1 || c === 2 ? 1n : -1n) }];
    }));
  }
  return tenthStencils.get(key);
}

function tenthCoefficient(stencil, leaves) {
  return stencil.reduce((total, { degree, linear, quadratic, overlap }) => {
    if (degree === 10) return total + 1n;
    const l = linear.reduce((a, i) => a + leaves[i], 0n);
    if (degree === 9) return total + l;
    const m = quadratic.reduce((a, i) => a + leaves[i], 0n);
    const second = binomialTwo(l) + m;
    if (degree === 8) return total + second;
    return total + l * (l - 1n) * (l - 2n) / 6n + l * m +
      overlap.reduce((a, sign, i) => a + sign * leaves[i], 0n);
  }, 0n);
}

function cubicPart(stencil, leafForms) {
  const n = leafForms[0].length;
  const coefficients = Array(n ** 3).fill(0n);
  for (const { degree, linear } of stencil) {
    if (degree !== 7) continue;
    const slopes = Array.from({ length: n }, (_, j) =>
      linear.reduce((sum, i) => sum + leafForms[i][j], 0n));
    for (let i = 1; i < n; i++) for (let j = i; j < n; j++) for (let k = j; k < n; k++) {
      coefficients[(i * n + j) * n + k] += slopes[i] * slopes[j] * slopes[k];
    }
  }
  return coefficients;
}

function ninthCoefficient(base, free) {
  const stencil = words.flatMap(word => {
    if (word.some((c, i) => c === 0 && free[i])) return [];
    const degree = word.reduce((sum, c, i) => sum + (c === 0 ? base[i] : c), 0);
    if (degree > 9) return [];
    assert(degree >= 7);
    return [{ degree, linear: colorsOf(word, 1), quadratic: colorsOf(word, 2) }];
  });
  function colorsOf(word, forbidden) {
    return word.flatMap((c, i) => c !== forbidden ? [i] : []);
  }
  return leaves => stencil.reduce((total, { degree, linear, quadratic }) => {
    if (degree === 9) return total + 1n;
    const sum = linear.reduce((a, i) => a + leaves[i], 0n);
    if (degree === 8) return total + sum;
    return total + binomialTwo(sum) + quadratic.reduce((a, i) => a + leaves[i], 0n);
  }, 0n);
}

function fieldLoads(prime, q) {
  const powers = colors.map(c => q ** c % prime);
  const sums = colors.map(c => powers.reduce((a, b, i) => a + (i === c ? 0 : b), 0) % prime);
  return Array.from({ length: prime - 1 }, (_, e) => colors.map(c => {
    if (sums[c] === 0) return 0;
    let power = 1;
    for (let t = 0; t < e; t++) power = power * sums[c] % prime;
    return powers[c] * power % prime;
  }));
}

const initialFieldChecks = [2, 3, 5, 6, 7, 8, 10, 11].map(q => [13, fieldLoads(13, q), q]);
function fieldValue(leaves, prime, loads) {
  let state;
  for (const e of leaves) {
    const local = loads[(e % (prime - 1) + prime - 1) % (prime - 1)];
    if (!state) state = local;
    else {
      const sum = state.reduce((a, b) => a + b, 0);
      state = local.map((load, c) => load * (sum - state[c]) % prime);
    }
  }
  return state.reduce((a, b) => a + b, 0) % prime;
}

const toBigInt = leaves => leaves.map(BigInt);
const variableSites = leaves => leaves.flatMap((e, i) => e >= cutoff ? [i] : []);
function features(leaves, coefficients = low(leaves), needKey = true) {
  const [minimum, leading, eighth, ninth] = coefficients;
  assert.equal(minimum, 7);
  const N = leaves.reduce((a, b) => a + b, 5);
  const big = toBigInt(leaves);
  const free = leaves.map(e => e >= cutoff);
  const jet = cubic(big, free);
  const units = roots.map(root => signedJet(big, root));
  const key = needKey ? [N % period, leading, eighth % period, ninth % 6, ...jet.slice(0, 4),
    ...units.flatMap(unit => unit.slice(0, 2)), ...fieldValues(leaves),
    ...initialFieldChecks.map(([prime, loads]) => fieldValue(leaves, prime, loads))].join() : null;
  const affine = [BigInt(N), BigInt(eighth), ...jet.slice(4, 8), ...units.flatMap(unit => unit.slice(2, 4))];
  return { key, affine, leaves, free, leading, eighth, ninth };
}

function verifyWithCompletePolynomials() {
  const cases = [];
  for (let a = 2; a <= 8; a++) for (let c = 2; c <= 8; c++) for (let e = 2; e <= 8; e++) {
    cases.push([a, 2, c, 2, e]);
  }
  for (let i = 0; i < 36; i++) {
    const spread = j => 5 + (i * j + j * j) % 13;
    cases.push([1, spread(3), spread(5), spread(7), spread(11)]);
    cases.push([spread(2), 2, i % 2 ? 1 : spread(5), spread(7), spread(13)]);
  }
  const countAt = (leaves, value) => BigInt(leaves.filter(e => e === value).length);
  const hit = (left, right) => BigInt(left === right);
  for (const leaves of cases) {
    const P = specialization(leaves.map(e => e + 1));
    const [a, b, c, d, e] = toBigInt(leaves);
    const A = a + c + e;
    const B = b + d;
    const x = a - e;
    const y = b - d;

    const actual = low(leaves);
    assert.equal(P.findIndex(v => v !== 0n), 7);
    assert(actual[1] >= 2);
    assert.deepEqual(actual.slice(1).map(BigInt), P.slice(7, 10));
    assert.equal(tenthCoefficient(tenthStencil(leaves), toBigInt(leaves)), P[10]);
    const jet = cubic(toBigInt(leaves), leaves.map(n => n >= cutoff));
    const reconstructed = Array.from({ length: prec }, (_, j) => jet.slice(2 * j, 2 * j + 2));
    let denominator = constant(one);
    for (let j = 0n; j < A + B; j++) denominator = product(denominator, leafFactors[1]);
    const horner = P.reduceRight((sum, coefficient) => plus(product(sum, q), constant([coefficient, 0n])), constant(zero));
    assert.deepEqual(product(denominator, reconstructed), horner);
    for (const [p, loads, evaluationPoint] of initialFieldChecks) {
      const value = P.reduceRight((sum, coefficient) => (sum * BigInt(evaluationPoint) + coefficient) % BigInt(p), 0n);
      assert.equal(BigInt(fieldValue(leaves, p, loads)), value);
    }

    if (a === 1n) {
      assert.equal(P[8], A + 2n * B + 10n);
      assert.equal(P[9], B * B + binomialTwo(A) + 5n * A + 6n * B + 26n + 2n * c - y);
    }
    if (b !== 2n || d !== 2n) continue;
    const odd = [a, c, e];
    const mask = Number(a === 2n) + 2 * Number(c === 2n) + 4 * Number(e === 2n);
    assert.equal(P[8], BigInt([28, 32, 32, 38, 32, 37, 38, 46][mask]));
    if (mask === 0) {
      const r = countAt(odd, 3n);
      assert.equal(P[9], 8n * A + 109n + 4n * r);
      if (r <= 1n) {
        const base = 301n + 54n * A + c + (5n * A * A - 2n * A * c + 5n * c * c + 3n * x * x) / 4n +
          4n * countAt(odd, 4n);
        const correction = r === 0n ? 0n : c === 3n ? 2n * A + 22n : A + c + 29n;
        assert.equal(P[10], base + correction);
      }
    }
    if (mask === 2) assert.equal(P[9], 10n * A + 129n + 6n * (hit(a, 3n) + hit(e, 3n)));
    if (mask === 1) assert.equal(P[9], 9n * A + c + 135n + 6n * hit(c, 3n) + 5n * hit(e, 3n));
  }
  return cases.length;
}

function columns(record) {
  if (!record.slopes) {
    record.slopes = variableSites(record.leaves).map(i =>
      features(record.leaves.with(i, record.leaves[i] + period), undefined, false).affine.map((v, j) => v - record.affine[j]));
  }
  return [record.affine, record.slopes];
}

function usedColumns(record, other, adjustForBase) {
  const core = columns(record);
  const endpoint = record.leading === 3 && other.leading === 3 && record.leaves[0] === 1 && other.leaves[0] === 1;
  const even = record.leaves.every(e => e >= 2) && other.leaves.every(e => e >= 2);
  if (!endpoint && !even) return core;
  const parityData = leaves => [leaves[0] + leaves[2] + leaves[4], leaves[1] + leaves[3]];
  const correction = r => BigInt(r.eighth - (endpoint ? r.leaves.reduce((sum, value) => sum + value, 0) : 0) -
    (endpoint ? 1 : record.leading) * parityData(r.leaves)[1]);
  const increment = adjustForBase ? correction(record) - correction(other) : 0n;
  const hits = BigInt(record.leading);
  const normalizedNinth = (leaves, ninth) => {
    const [A, B] = parityData(leaves).map(BigInt);
    if (endpoint) return BigInt(ninth) - B * B - binomialTwo(A) +
      increment * (A - 2n * B) - increment * increment - increment * (increment + 1n) / 2n;
    // Twice the ninth coefficient avoids dividing the predicted even-sum change by the leading coefficient.
    return 2n * hits * (BigInt(ninth) - hits * binomialTwo(B)) -
      2n * hits * increment * B - increment * increment + hits * increment;
  };
  const value = normalizedNinth(record.leaves, record.ninth);
  const slopes = variableSites(record.leaves).map(i => {
    const leaves = record.leaves.with(i, record.leaves[i] + period);
    return normalizedNinth(leaves, low(leaves)[3]) - value;
  });
  return [[...core[0], value], core[1].map((row, i) => [...row, slopes[i]])];
}

function sameResolution(leaves) {
  const mismatch = leaves.findIndex((e, i) => e !== leaves[leaves.length - i - 1]);
  return mismatch < 0 || leaves[mismatch] < leaves[leaves.length - mismatch - 1];
}

function leafForms(record, { basis, dimension }, offset) {
  const result = record.leaves.map((e, i) => {
    const row = record.free[i] ? basis[offset++].map(v => v * BigInt(period)) : Array(dimension + 1).fill(0n);
    row[0] += BigInt(e);
    return row;
  });
  return [result, offset];
}

function equalForms(a, b) {
  return a.every((row, i) => row.every((value, j) => value === b[i][j]));
}

function highJets(record) {
  const ninth = ninthCoefficient(record.leaves, record.free);
  return leaves => [ninth(leaves), ...cubic(leaves, record.free).slice(8),
    ...roots.flatMap(root => signedJet(leaves, root).slice(4))];
}

const testedModuli = [...moduli, 16, 19, 25, 27];
function highDifferences(record, other, left, right) {
  const aJet = highJets(record);
  const bJet = highJets(other);
  const aTenth = tenthStencil(record.leaves);
  const bTenth = tenthStencil(other.leaves);
  const aCubic = cubicPart(aTenth, left);
  const bCubic = cubicPart(bTenth, right);
  const includeTenth = aCubic.every((coefficient, i) => coefficient === bCubic[i]);
  return (a, b) => {
    const rhs = bJet(b);
    const differences = [varianceDifference(a, b), ...aJet(a).map((v, i) => v - rhs[i])];
    if (includeTenth) differences.push(tenthCoefficient(aTenth, a) - tenthCoefficient(bTenth, b));
    return differences;
  };
}

function twiceDirectionalQuotient(poly, direction) {
  const row = Array(direction.length + 1).fill(0n);
  for (let i = 0; i < direction.length; i++) {
    row[0] += 2n * poly[0][i + 1] * direction[i];
    row[i + 1] += 2n * poly[i + 1][i + 1] * direction[i];
    for (let j = i + 1; j < direction.length; j++) {
      row[i + 1] += poly[i + 1][j + 1] * direction[j];
      row[j + 1] += poly[i + 1][j + 1] * direction[i];
    }
  }
  return row;
}

function rankOne(record, left, right, dimension) {
  const sites = variableSites(record.leaves);
  if (!sites.every(i => left[i][0] === right[i][0])) return "nonzeroDifferenceOrigin";
  const differences = Array.from({ length: dimension }, (_, j) =>
    sites.map(i => (right[i][j + 1] - left[i][j + 1]) / BigInt(period)));
  const first = differences.find(col => col.some(c => c !== 0n));
  assert(first);
  const common = first.reduce(gcd, 0n);
  const direction = first.map(value => value / common);
  const pivot = direction.findIndex(c => c !== 0n);
  if (!differences.every(col => direction.every((c, i) => c * col[pivot] === direction[pivot] * col[i]))) return "rankAtLeastTwo";
  const jets = highJets(record);
  const polys = quadraticCoefficients(parameters => {
    const leaves = toBigInt(record.leaves);
    sites.forEach((i, j) => { leaves[i] += BigInt(period) * parameters[j]; });
    return [varianceDifference(leaves, Array(5).fill(0n)), ...jets(leaves)];
  }, sites.length);
  const rows = polys.map(poly => twiceDirectionalQuotient(poly, direction));
  const equations = Array.from({ length: sites.length + 1 }, (_, j) => rows.map(row => row[j]));
  const [result, remaining] = rationalSystem([equations[0], equations.slice(1)], [Array(rows.length).fill(0n), []]);
  if (result !== "survived") return result;

  if (record.leaves.every((value, i) => value === record.leaves[4 - i]) && sites.every((i, j) =>
    direction[j] === -direction[sites.indexOf(4 - i)])) {
    const symmetric = sites.every((i, j) => {
      const atMirror = sites.indexOf(4 - i);
      const form = Array.from({ length: sites.length + 1 }, (_, k) => BigInt(k === j + 1) - BigInt(k === atMirror + 1));
      return substitute(remaining, form, 1n).exponent.every(value => value === 0n);
    });
    if (symmetric) return "forcedReflection";
  }
  return "directionSurvived";
}

function sameDirection(left, right, dimension) {
  const columns = Array.from({ length: dimension + 1 }, (_, j) => right.map((row, i) => row[j] - left[i][j]));
  const first = columns.find(column => column.some(value => value !== 0n));
  if (!first) return null;
  const g = first.reduce(gcd, 0n);
  const direction = first.map(value => value / g);
  const pivot = direction.findIndex(value => value !== 0n);
  return columns.every(column => column.every((value, i) => value * direction[pivot] === column[pivot] * direction[i])) ?
    [direction, pivot] : null;
}

function onForms(coefficients, forms) {
  const result = Array(forms[0].length).fill(0n);
  result[0] = coefficients[0];
  for (let i = 0; i < forms.length; i++) for (let j = 0; j < result.length; j++) {
    result[j] += coefficients[i + 1] * forms[i][j];
  }
  return result;
}

function feasible(input, dimension) {
  let rows = input;
  const simplify = list => {
    const deduplicated = new Map();
    for (const row of list) {
      if (row.slice(1).every(c => c === 0n)) {
        if (row[0] < 0n) return null;
        continue;
      }
      const reduced = primitive(row);
      const key = reduced.slice(1).join();
      if (!deduplicated.has(key) || reduced[0] < deduplicated.get(key)[0]) deduplicated.set(key, reduced);
    }
    return [...deduplicated.values()];
  };
  rows = simplify(rows);
  if (rows === null) return false;
  const remaining = Array.from({ length: dimension }, (_, i) => i + 1);
  while (remaining.length) {
    const cost = i => rows.filter(row => row[i] > 0n).length * rows.filter(row => row[i] < 0n).length;
    const i = remaining.reduce((first, j) => cost(j) < cost(first) ? j : first);
    remaining.splice(remaining.indexOf(i), 1);
    const positive = rows.filter(row => row[i] > 0n);
    const negative = rows.filter(row => row[i] < 0n);
    const next = rows.filter(row => row[i] === 0n);
    for (const p of positive) for (const n of negative) next.push(p.map((x, j) => p[i] * n[j] - n[i] * x));
    rows = simplify(next);
    if (rows === null) return false;
  }
  return true;
}

function terminalEvenTwo(record, other) {
  function nearFirst(leaves) {
    if (leaves[1] === 2 && leaves[3] === 14) return leaves;
    if (leaves[1] === 14 && leaves[3] === 2) return leaves.toReversed();
    return null;
  }
  const a = nearFirst(record.leaves);
  const b = nearFirst(other.leaves);
  if (!a || !b || a[2] !== 8 || b[2] !== 8) return false;
  const ends = [a[0], a[4], b[0], b[4]];
  return ends.every(e => e >= 5 && (e - ends[0]) % period === 0);
}

const rootPolynomials = new Map();
function sharedRootPolys(residues, step, kind, omit) {
  const key = [kind, step, residues, omit].join("/");
  if (!rootPolynomials.has(key)) {
    const ninth = kind === "ninth" ? ninthCoefficient(residues.map(Number), omit) : null;
    rootPolynomials.set(key, quadraticCoefficients(parameters => {
      const leaves = residues.map((base, i) => base + ((kind === "unit" || omit[i]) ? step * parameters[i] : 0n));
      if (kind === "unit") return roots.flatMap(root => signedJet(leaves, root).slice(4));
      if (ninth) return [ninth(leaves)];
      return cubic(leaves, omit).slice(8, kind === "cube4" ? 10 : 12);
    }, 5));
  }
  return rootPolynomials.get(key);
}

function excludeByTransfer(a, b, left, right, lattice) {
  const { dimension, basis } = lattice;
  const line = sameDirection(left, right, dimension);
  if (!line) return null;
  const [direction, pivot] = line;
  const combined = left.map((row, i) => row.map((value, j) => value + right[i][j]));
  const distance = direction.map((_, i) => direction.reduce((sum, d, j) =>
    sum + d * (-3n) ** BigInt(4 - Math.abs(i - j)), 0n));
  const equations = [onForms([-6n * distance.reduce((sum, d) => sum + d, 0n), ...distance], combined)];

  function addShared(step, kind, omit = []) {
    const bases = toBigInt(a.leaves);
    if (!left.every((row, i) => (row[0] - bases[i]) % step === 0n && (right[i][0] - bases[i]) % step === 0n &&
      row.slice(1).every(value => value % step === 0n) && right[i].slice(1).every(value => value % step === 0n))) return;
    const transformed = combined.map((row, i) => row.map((u, j) => (u - (j === 0 ? 2n * bases[i] : 0n)) / step));
    for (const poly of sharedRootPolys(bases, step, kind, omit)) {
      equations.push(onForms(twiceDirectionalQuotient(poly, direction), transformed));
    }
  }
  addShared(4n, "unit");
  for (const [threshold, kind] of [[5, "cube4"], [6, "cube5"]]) {
    const omit = a.leaves.map((e, i) => e >= threshold && b.leaves[i] >= threshold);
    if (omit.every((drop, i) => drop || a.leaves[i] === b.leaves[i] && a.leaves[i] < threshold)) {
      // Fixed low coordinates need no increments, so omit any polynomial changes there.
      addShared(12n, kind, omit);
    }
  }
  const shared = a.leaves.map((e, i) => e >= 5 && b.leaves[i] >= 5);
  if (shared.every((drop, i) => drop || (a.leaves[i] === b.leaves[i] && a.leaves[i] < 5))) {
    const isSafe = record => {
      const initial = toBigInt(record.leaves);
      return ninthCoefficient(record.leaves, shared)(initial) === ninthCoefficient(record.leaves, record.free)(initial);
    };
    if (isSafe(a) && isSafe(b)) addShared(12n, "ninth", shared);
  }

  let rows = [];
  for (const equation of equations) {
    if (substitute(rows, equation, 1n).exponent.every(value => value === 0n)) continue;
    rows = addEquation(rows, equation);
    if (rows === null) return "transferInconsistent";
  }
  const reduced = integerLattice(rows, dimension);
  if (!reduced) return "transferNoninteger";
  const transform = form => dimension > 0 ? onForms(form, reduced.basis) : [form[0]];
  const inequalities = basis.map(transform);
  const change = right[pivot].map((value, j) => value - left[pivot][j]);
  if ([-1n, 1n].every(sign => {
    const bound = change.map((value, j) => sign * value - (j === 0 ? 1n : 0n));
    return !feasible([...inequalities, transform(bound)], reduced.dimension);
  })) return "transferNegative";
  return null;
}

const buckets = new Map();
const stats = { completeChecks: verifyWithCompletePolynomials(), types: 0, keys: 0, pairs: 0, affine: 0, latticeEmpty: 0, identity: 0, modular: 0,
  direction: {}, transfer: {}, sameLift: {}, directionalLift: {}, crossLift: {}, chartLift: {},
  refinement: {}, refined: 0, terminal: 0, remaining: 0 };
for (let a = 1; a < cutoff + period; a++) for (let b = 2; b < cutoff + period; b++) {
  for (let c = 1; c < cutoff + period; c++) for (let d = 2; d < cutoff + period; d++) {
    for (let e = 1; e < cutoff + period; e++) {
      if (Number(a === 1) + Number(c === 1) + Number(e === 1) > 1) continue;
      if (a !== 1 && c !== 1 && e !== 1 && b !== 2 && d !== 2) continue;
      const leaves = [a, b, c, d, e];
      if (!sameResolution(leaves)) continue;
      const record = features(leaves);
      const bucket = buckets.get(record.key) ?? [];
      bucket.push(record);
      buckets.set(record.key, bucket);
      stats.types++;
    }
  }
}
stats.keys = buckets.size;
console.log(JSON.stringify({ types: stats.types, keys: stats.keys }));

for (const bucket of buckets.values()) for (let i = 0; i < bucket.length; i++) for (let j = i; j < bucket.length; j++) {
  const a = bucket[i];
  const b = bucket[j];
  stats.pairs++;
  const [status, rows, variables] = rationalSystem(usedColumns(a, b, true), usedColumns(b, a, false));
  if (status !== "survived") continue;
  stats.affine++;
  const lattice = integerLattice(rows, variables);
  if (!lattice) { stats.latticeEmpty++; continue; }
  const { dimension } = lattice;
  const [left, offset] = leafForms(a, lattice, 0);
  const [right] = leafForms(b, lattice, offset);
  if (equalForms(left, right) || equalForms(left, right.toReversed())) {
    stats.identity++;
    continue;
  } else if (i === j) {
    const sites = variableSites(a.leaves);
    const slopes = usedColumns(a, a, true)[1];
    const prime = affineUnitLiftingPrime(a.leaves, sites, period, slopes);
    if (prime) {
      stats.sameLift[prime] = (stats.sameLift[prime] ?? 0) + 1;
      continue;
    }
    const outcome = rankOne(a, left, right, dimension);
    stats.direction[outcome] = (stats.direction[outcome] ?? 0) + 1;
    if (["inconsistent", "negative", "noninteger", "forcedReflection"].includes(outcome)) continue;
    const base = toBigInt(a.leaves);
    const differenceForms = base.map((e, i) => [e, ...sites.map(j => BigInt(period) * BigInt(i === j))]);
    const jets = highJets(a);
    const polynomials = quadraticCoefficients(parameters => {
      const leaves = differenceForms.map(row => evaluate(row, parameters));
      return [varianceDifference(leaves, base), ...jets(leaves)];
    }, sites.length);
    const directional = directionalLiftingObstruction(a.leaves, sites, period, slopes, polynomials);
    if (directional) {
      stats.directionalLift[directional] = (stats.directionalLift[directional] ?? 0) + 1;
      continue;
    }
  } else {
    const transfer = excludeByTransfer(a, b, left, right, lattice);
    if (transfer) {
      stats.transfer[transfer] = (stats.transfer[transfer] ?? 0) + 1;
      continue;
    }
    if (affinePairUnitLiftingPrime(a.leaves, left, right)) {
      stats.crossLift.direct = (stats.crossLift.direct ?? 0) + 1;
      continue;
    }
    if (affinePairUnitLiftingPrime(a.leaves, left, right.toReversed())) {
      stats.crossLift.reverse = (stats.crossLift.reverse ?? 0) + 1;
      continue;
    }
    const difference = highDifferences(a, b, left, right);
    const quad = quadraticCoefficients(parameters => difference(
      left.map(row => evaluate(row, parameters)), right.map(row => evaluate(row, parameters))), dimension);
    if (testedModuli.some(m => (dimension <= 5 || m <= 5) && !permitsResidue(quad, m, dimension))) {
      stats.modular++;
      continue;
    }
    const lifting = chartLiftingObstruction(left, right, period, quad);
    if (lifting) {
      stats.chartLift[lifting.prime] = (stats.chartLift[lifting.prime] ?? 0) + 1;
      continue;
    }
  }
  const result = refineQuadraticChart(left, right, {
    lowerLeft: a.leaves, lowerRight: b.leaves,
    invariantDifference: highDifferences(a, b, left, right),
    extraObstruction: (x, y, p) => Boolean(affinePairUnitLiftingPrime(a.leaves, x, y) ||
      affinePairUnitLiftingPrime(a.leaves, x, y.toReversed()) || chartLiftingObstruction(x, y, period, p))
  });
  for (const [key, number] of Object.entries(result.outcomes)) {
    stats.refinement[key] = (stats.refinement[key] ?? 0) + number;
  }
  if (result.proved) stats.refined++;
  else if (terminalEvenTwo(a, b)) stats.terminal++;
  else {
    stats.remaining++;
    console.log(`${a.leaves} vs ${b.leaves} dim ${dimension}: ${result.remainders.length} remaining affine charts`);
  }
}
console.log(JSON.stringify(stats));
assert.equal(stats.remaining, 0);
