import assert from 'node:assert/strict';
import { writeFileSync } from 'node:fs';
import { pathToFileURL } from 'node:url';

const variable = (count, j) => Array.from({ length: count + 1 }, (_, i) => i === j ? 1n : 0n);
const variablesOf = (count) => Array.from({ length: count }, (_, i) => variable(count, i + 1));
const plus = (x, y) => x.map((t, i) => t + y[i]);
const sum = (vectors) => vectors.reduce(plus);
const difference = (x, y, cx = 1n, cy = 1n) => x.map((t, i) => cx * t - cy * y[i]);

function terms(gaps, coefficient, offset) {
  const result = [];
  const span = sum(gaps);
  for (let i = 0; i < gaps.length; i++) {
    for (let j = i + 1; j <= gaps.length; j++) {
      const exponent = difference(difference(span, sum(gaps.slice(i, j))), offset);
      result.push({ exponent, denominator: 1n, coefficient });
    }
  }
  return result;
}

function gcd(a, b) {
  if (a < 0n) a = -a;
  if (b < 0n) b = -b;
  while (b !== 0n) [a, b] = [b, a % b];
  return a;
}

function primitive(row) {
  const divisor = row.reduce(gcd, 0n);
  return divisor === 0n ? row : row.map(x => x / divisor);
}

// Rows are equations f=0 for integer affine forms f, each with a positive pivot.
function addEquation(rows, f) {
  for (const [pivot, row] of rows) {
    if (f[pivot] !== 0n) f = primitive(difference(f, row, row[pivot], f[pivot]));
  }
  const p = f.findIndex((x, i) => i > 0 && x !== 0n);
  if (p === -1) {
    assert.notEqual(f[0], 0n, 'identical forms should have been merged');
    return null;
  }
  if (f[p] < 0n) f = f.map(x => -x);
  return [...rows.map(([pivot, row]) =>
    [pivot, row[p] === 0n ? row : primitive(difference(row, f, f[p], row[p]))]), [p, f]]
    .sort(([p], [q]) => p - q);
}

function substitute(rows, exponent, denominator) {
  for (const [p, row] of rows) {
    if (exponent[p] === 0n) continue;
    const numerator = difference(exponent, row, row[p], exponent[p]);
    const divisor = numerator.reduce(gcd, denominator * row[p]);
    exponent = numerator.map(x => x / divisor);
    denominator = denominator * row[p] / divisor;
  }
  return { exponent, denominator };
}

// Normalize without evaluating the free variables. If z=-3 then c z^e can be
// replaced by (c-3k) z^e - k z^(e+1), reducing total coefficient magnitude.
function normalizePolynomial(rows, input, carry) {
  const table = new Map();
  function put(term) {
    const key = `${term.exponent}/${term.denominator}`;
    const old = table.get(key);
    if (old) old.coefficient += term.coefficient;
    else table.set(key, term);
  }
  for (const t of input) {
    put({ ...substitute(rows, t.exponent, t.denominator), coefficient: t.coefficient });
  }
  let again = carry;
  while (again) {
    again = false;
    for (const t of table.values()) {
      const k = t.coefficient / 3n;
      if (k === 0n) continue;
      t.coefficient -= 3n * k;
      const next = t.exponent.slice();
      next[0] += t.denominator;
      put({ exponent: next, denominator: t.denominator, coefficient: -k });
      again = true;
    }
  }
  return [...table.values()].filter(t => t.coefficient !== 0n);
}

function memoKey(rows, variables) {
  // The 16-bit mask and canonical signed varints encode the entire RREF.
  // Singleton pivot columns are implicit, with their positive entries last.
  assert(variables <= 16);
  let mask = 0;
  for (const [pivot] of rows) mask |= 1 << (pivot - 1);
  const bytes = [mask & 255, mask >> 8];
  for (const [, row] of rows) {
    for (let i = 0; i <= variables; i++) {
      if (i > 0 && (mask & (1 << (i - 1))) !== 0) continue;
      put(row[i]);
    }
  }
  for (const [pivot, row] of rows) put(row[pivot]);
  return String.fromCharCode(...bytes);
  function put(coefficient) {
    let n = coefficient < 0n ? -2n * coefficient - 1n : 2n * coefficient;
    while (n >= 128n) {
      bytes.push(128 + Number(n & 127n));
      n >>= 7n;
    }
    bytes.push(Number(n));
  }
}

function certify(variables, original, initialRows, onHomometric) {
  const memo = new Set();
  let rejectedVariables = 0, uniquelyMinimal = 0, inconsistent = 0, maximumRank = 0, homometric = 0;

  function check(rows, input, minimum, competitors) {
    const key = memoKey(rows, variables.length);
    if (memo.has(key)) return;
    maximumRank = Math.max(maximumRank, rows.length);

    for (const f of variables) {
      const { exponent, denominator } = substitute(rows, f, 1n);
      const coefficients = exponent.slice(1);
      // The free coordinates are original variables, each at least one.
      if ((coefficients.every(x => x <= 0n) && exponent.reduce((x, y) => x + y) < denominator)
          || (coefficients.every(x => x === 0n) && exponent[0] % denominator !== 0n)) {
        memo.add(key);
        rejectedVariables++;
        return;
      }
    }

    if (minimum) {
      const least = substitute(rows, minimum.exponent, minimum.denominator);
      for (const t of competitors) {
        if (t === minimum) continue;
        const rival = substitute(rows, t.exponent, t.denominator);
        const delta = difference(rival.exponent, least.exponent, least.denominator, rival.denominator);
        // This rejection depends on the incoming branch's proposed minimum.
        // Do not memoize such a rejection by equations alone.
        if (delta.slice(1).every(x => x <= 0n) && delta.reduce((a, b) => a + b) < 0n) return;
      }
    }
    memo.add(key);
    const reduced = normalizePolynomial(rows, input, true);
    if (reduced.length === 0) {
      // Test the ORIGINAL sum with no carries. Equality of exponent forms
      // here is an identity of the full distance-complement polynomials.
      const raw = normalizePolynomial(rows, original, false);
      if (raw.length !== 0) assert.fail(JSON.stringify({ rows, raw }, stringifyBigInt));
      homometric++;
      onHomometric?.(rows);
      return;
    }
    const minimumCandidates = reduced.filter(x => !reduced.some(y => {
      if (x === y) return false;
      const comparison = difference(x.exponent, y.exponent, y.denominator, x.denominator);
      return comparison.slice(1).every(z => z >= 0n) && comparison.reduce((a, b) => a + b) > 0n;
    }));
    assert(minimumCandidates.length > 0);
    if (minimumCandidates.length === 1) {
      uniquelyMinimal++;
      return;
    }

    // The residue sum at an actual least exponent is divisible by three.
    const residues = [[], []];
    for (const term of minimumCandidates) {
      residues[term.coefficient === 1n || term.coefficient === -2n ? 0 : 1].push(term);
    }
    const equality = (x, y) => difference(x.exponent, y.exponent, y.denominator, x.denominator);
    for (const x of residues[0]) for (const y of residues[1]) {
      const next = addEquation(rows, equality(x, y));
      if (next) check(next, reduced, x, minimumCandidates);
      else inconsistent++;
    }
    for (const residue of residues) {
      for (let i = 0; i < residue.length; i++) for (let j = i + 1; j < residue.length; j++) {
        const next = addEquation(rows, equality(residue[i], residue[j]));
        if (!next) continue;
        for (let k = j + 1; k < residue.length; k++) {
          const relation = equality(residue[i], residue[k]);
          const rem = substitute(next, relation, 1n).exponent;
          if (rem.every(value => value === 0n)) check(next, reduced, residue[i], minimumCandidates);
          else {
            const third = addEquation(next, relation);
            if (third) check(third, reduced, residue[i], minimumCandidates);
            else inconsistent++;
          }
        }
      }
    }
  }
  check(initialRows, original);
  return { symbolicStates: memo.size, rejectedVariables, uniquelyMinimal,
    inconsistent, maximumRank, homometric, carryOnly: 0 };
}

const stringifyBigInt = (_, value) => typeof value === 'bigint' ? value.toString() : value;

export function verifySevenEnergy({ onHomometric } = {}) {
  // Last gaps are at least the shared first gap a. The variables x and y
  // are one plus their excess over a, so all eleven variables are positive.
  const variables = variablesOf(11);
  const [a, b, c, d, e, x, b2, c2, d2, e2, y] = variables;
  const one = variable(11, 0);
  const A = [a, b, c, d, e, difference(plus(a, x), one)];
  const B = [a, b2, c2, d2, e2, difference(plus(a, y), one)];
  const initialRows = addEquation([], difference(sum(A), sum(B)));
  assert(initialRows);
  const original = [...terms(A, 1n, a), ...terms(B, -1n, a)];
  assert.equal(original.length, 42);
  return certify(variables, original, initialRows, onHomometric);
}

export { addEquation, difference, gcd, plus, primitive, substitute, sum, variable, variablesOf };

if (process.argv[1] && import.meta.url === pathToFileURL(process.argv[1]).href) {
  const [option, leafPath] = process.argv.slice(2);
  assert(option === undefined || (option === '--leaves' && leafPath));
  const start = performance.now();
  const leaves = [];
  const stats = verifySevenEnergy({ onHomometric: leafPath ? rows => leaves.push(rows) : undefined });
  if (leafPath) writeFileSync(leafPath, JSON.stringify(leaves, stringifyBigInt));
  console.log(JSON.stringify({ ...stats, elapsedSeconds: (performance.now() - start) / 1000,
    peakRssKiB: process.resourceUsage().maxRSS }));
}


