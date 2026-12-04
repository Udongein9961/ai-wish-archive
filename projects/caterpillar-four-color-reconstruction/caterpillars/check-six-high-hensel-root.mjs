import assert from 'node:assert/strict';
import { pathToFileURL } from 'node:url';
import { readHighPhaseFiles } from './six-high-phase-records.mjs';
import { highPhaseDirectionModes } from './check-six-high-same-polar.mjs';
import { hasFullColumnRank } from './check-six-high-phase-field.mjs';
import { palindromeCertificate } from './check-six-high-palindromic.mjs';
import { signedLinearForms } from './check-six-high-same-phases.mjs';
import { henselLiftRows, henselUnitPoints } from './leaf-hensel-root-lifting.mjs';
import { unitLiftRows } from './leaf-exponent-lifting.mjs';

const prime = 13, period = 12;
const mod = n => (n % prime + prime) % prime;
const leftAlternating = [1, 0, 1, 0, 1, 0];

function directRows(phase, ordered) {
  const affine = signedLinearForms(phase);
  return [...affine, ...(ordered ? [leftAlternating] : []),
    ...unitLiftRows(phase, period, prime), ...henselLiftRows(phase, period, prime)]
    .map(row => row.map(mod));
}

export function highHenselCertificate(phase, palindromic, ordered = false) {
  if (palindromic) return palindromeCertificate(phase, { primes: [prime], extraPoints: henselUnitPoints });
  const rows = directRows(phase, ordered);
  return hasFullColumnRank(rows, 6, prime) ? { prime, kind: 'direct', rows } : null;
}

function independentRows(rows, width) {
  const reduced = rows.map(row => row.slice()), original = rows.map(row => row.slice());
  let rank = 0;
  for (let j = 0; j < width; j++) {
    const pivot = reduced.findIndex((row, i) => i >= rank && row[j] !== 0);
    if (pivot < 0) continue;
    [reduced[rank], reduced[pivot]] = [reduced[pivot], reduced[rank]];
    [original[rank], original[pivot]] = [original[pivot], original[rank]];
    let inverse = 1;
    while (mod(inverse * reduced[rank][j]) !== 1) inverse++;
    for (let i = rank + 1; i < reduced.length; i++) {
      const factor = mod(reduced[i][j] * inverse);
      reduced[i] = reduced[i].map((n, k) => mod(n - factor * reduced[rank][k]));
    }
    rank++;
  }
  return original.slice(0, rank);
}

function examples() {
  const roots = henselUnitPoints(period, prime).map(({ lift, vanishing, lambda }) => [lift, vanishing, lambda]);
  assert.deepEqual(roots, [
    [54, [1], [9, 0, 10, 8]], [146, [0, 3], [0, 4, 4, 0]],
    [72, [2], [5, 7, 0, 6]], [22, [0, 3], [0, 4, 4, 0]],
  ]);
  const palindrome = [12, 11, 11, 11, 11, 12], ordinary = [8, 7, 11, 7, 7, 12];
  const gram = highHenselCertificate(palindrome, true);
  assert.equal(gram.kind, 'hensel');
  assert.equal(gram.point, 54);
  const palindromeRows = independentRows(gram.rows, 9);
  assert.equal(palindromeRows.length, 9);
  assert.equal(independentRows(gram.rows.slice(0, -1), 9).length, 8);
  const direct = highHenselCertificate(ordinary, false);
  const directMatrix = independentRows(direct.rows, 6);
  assert.equal(directMatrix.length, 6);
  console.log(JSON.stringify({ roots, palindrome, palindromeRows, ordinary, directMatrix }));
}

function screen(paths) {
  const inputs = readHighPhaseFiles(paths, 'polar', highPhaseDirectionModes);
  const stats = { types: 0, invariants: 0, units: 0, direct: 0, hensel: 0, remaining: 0 };
  for (const { candidates } of inputs) {
    for (const { phase, palindromic, modes } of candidates) {
      stats.types++;
      const ordered = modes[1] !== 'open';
      const cert = highHenselCertificate(phase, palindromic, ordered);
      if (cert) stats[cert.kind]++;
      else {
        stats.remaining++;
        console.log(JSON.stringify({ phase, palindromic, modes }));
      }
    }
  }
  console.log(JSON.stringify(stats));
}

if (process.argv[1] && pathToFileURL(process.argv[1]).href === import.meta.url) {
  if (process.argv.length === 2) examples();
  else screen(process.argv.slice(2));
}
