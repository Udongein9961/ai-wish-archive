import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import { leadingTerms, verify } from './check-four-long-spine.mjs';

let clipped = 0, eligible = 0, leastNext = Infinity;
let witness;
for (let a = 1; a <= 6; a++) for (let b = 0; b <= 6; b++) for (let c = 0; c <= 6; c++) {
  for (let d = 0; d <= 6; d++) for (let e = 1; e <= 6; e++) {
    clipped++;
    const leaves = [a, b, c, d, e];
    const [minimum, leading, next] = leadingTerms(leaves);
    if (minimum !== 6 || leading !== 1) continue;
    eligible++;
    if (next < leastNext) { leastNext = next; witness = leaves; }
  }
}
assert.equal(leastNext, 9);
assert.deepEqual(specialization(witness.map(x => x + 1)).slice(6, 8), [1n, 9n]);
console.log(JSON.stringify({ clipped, eligible, leastNext, witness }));

const options = process.argv.slice(2);
const refineKey = options.includes('--refined');
const arg = options.filter(x => x !== '--refined').map(Number);
const minima = arg.length ? [arg[0]] : [4, 5, 6, 7];
assert(arg.length <= 2 && minima.every(x => [4, 5, 6, 7].includes(x)));
for (const minimum of minima) {
  const lengths = minimum === 7 ? [6, 7, 8, 9, 10, 11, 12] :
    Array.from({ length: Math.min(10, 2 * minimum - 1) - 5 }, (_, i) => i + 6);
  if (arg.length === 2) assert(lengths.includes(arg[1]));
  for (const length of lengths) {
    if (arg.length === 2 && length !== arg[1]) continue;
    const useRefinement = refineKey || (minimum === 7 && (length === 10 || length === 11));
    const stats = verify(length, { shorterLength: 5, minimum, maximum: minimum,
      cutoff: minimum >= 6 ? 6 : 5, refineKey: useRefinement });
    console.log(JSON.stringify({ minimum, ...stats }));
  }
}
