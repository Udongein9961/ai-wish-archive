import assert from 'node:assert/strict';
import { profile } from './encoded-color-profile.mjs';

function pathAdjacent(n) {
  return Array.from({length:n}, (_, i) => [i-1,i+1].filter(j => j>=0 && j<n));
}

function extractSetFromGroup(rows) {
  const ones = rows.filter(r => r.sizes[1] === 1).map(r => r.sums[1]).sort((a,b) => a-b);
  if (rows.some(r => r.sizes[1] === 0)) return ones;
  assert.equal(ones.length,2);
  const [a,b] = ones;
  const polynomial = new Map(rows.filter(r => r.sizes[1] === 2).map(r => [r.sums[1],r.number]));
  const isolates = [];
  while (polynomial.size) {
    const lowest = Math.min(...polynomial.keys());
    const w = lowest-a;
    assert(w > 0);
    isolates.push(w);
    for (const exponent of [a+w,b+w]) {
      const count = polynomial.get(exponent);
      assert(count > 0n);
      if (count === 1n) polynomial.delete(exponent);
      else polynomial.set(exponent,count-1n);
    }
  }
  return [a,b,...isolates];
}

function reconstruct(records, n) {
  const labels = [...new Set(records.filter(r => r.sizes[2] === 1).map(r => r.sums[2]))];
  assert.equal(labels.length,n);
  const groups = new Map();
  for (const record of records) {
    if (record.sizes[0] !== n/2) continue;
    const key = record.sums[0];
    if (!groups.has(key)) groups.set(key,[]);
    groups.get(key).push(record);
  }
  assert.equal(groups.size,n/2+1);
  const sets = [...groups.values()].map(rows => {
    const omit = extractSetFromGroup(rows);
    assert.equal(omit.length,n/2);
    assert.equal(new Set(omit).size,omit.length);
    return new Set(labels.filter(w => !omit.includes(w)));
  });
  const neighbours = sets.map((s,i) => sets.flatMap((t,j) => i !== j && s.difference(t).size===1 ? [j] : []));
  let current = neighbours.findIndex(ns => ns.length===1);
  assert(current >= 0);
  let previous = -1;
  const word = [];
  while (word.length < n) {
    const candidate = neighbours[current].filter(j => j !== previous);
    assert.equal(candidate.length,1);
    const next = candidate[0];
    word.push(...sets[next].difference(sets[current]),...sets[current].difference(sets[next]));
    previous = current;
    current = next;
  }
  return word;
}

function* permutations(remaining, prefix = []) {
  if (!remaining.length) yield prefix;
  for (const [i,w] of remaining.entries()) {
    yield* permutations([...remaining.slice(0,i),...remaining.slice(i+1)],[...prefix,w]);
  }
}

let tested = 0;
let oddRepeats = 0;
for (const n of [2,4,6,8]) {
  const adjacent = pathAdjacent(n);
  for (const word of permutations(Array.from({length:n},(_,i) => i+1))) {
    if (word[0]>word.at(-1)) continue;
    let s = 0;
    const even = [0];
    const odd = [];
    word.forEach((w,i) => {
      s += i%2 ? -w : w;
      (i%2 ? even : odd).push(s);
    });
    if (new Set(even).size !== even.length) continue;
    const recovered = reconstruct([...profile(adjacent,word,3)],n);
    assert(recovered.join(',') === word.join(',') || recovered.join(',') === word.toReversed().join(','));
    tested++;
    if (new Set(odd).size !== odd.length) oddRepeats++;
  }
}
assert(oddRepeats>0);
console.log(JSON.stringify({tested,oddRepeats}));
