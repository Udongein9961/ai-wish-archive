import assert from 'node:assert/strict';
import { profile } from './encoded-color-profile.mjs';
import { specialization } from './coloring-polynomial.mjs';
import { recoverThreeColorProfile } from './check-leaf-amplification-bounds.mjs';

function pathAdjacent(length) {
  return Array.from({length}, (_, i) => [i-1, i+1].filter(j => 0 <= j && j < length));
}

function isEligible(word) {
  const n = word.length;
  const prefix = [0];
  word.forEach((w, i) => prefix.push(prefix[i] + (i%2 ? -w : w)));
  const delta = prefix.at(-1);
  if (n%2) return new Set(prefix.slice(0, -1).map((s, i) => i%2 ? delta-s : s)).size === n;
  const values = delta ? prefix : prefix.slice(0, -1);
  return new Set(values.map((s, i) => `${s},${i%2}`)).size === values.length;
}

function walk(edges, start, stop, directed, firstLabel) {
  const word = [];
  const used = new Set();
  let current = start;
  while (word.length < edges.length) {
    const choices = edges.filter(e => !used.has(e.w) && (e.a === current || (!directed && e.b === current)));
    const allowed = !word.length && firstLabel !== undefined ? choices.filter(e => e.w === firstLabel) : choices;
    assert.equal(allowed.length, 1);
    const edge = allowed[0];
    used.add(edge.w);
    word.push(edge.w);
    current = edge.a === current ? edge.b : edge.a;
  }
  assert.equal(current, stop);
  return word;
}

function reconstruct(records) {
  const marks = new Map();
  const unmarked = [];
  for (const { sizes, sums, number } of records) {
    const row = { h: sizes[0]-sizes[1], z: sums[0]-sums[1], number };
    if (sizes[2] === 0) unmarked.push(row);
    if (sizes[2] === 1) {
      const w = sums[2];
      if (!marks.has(w)) marks.set(w, []);
      marks.get(w).push(row);
    }
  }
  const length = marks.size;
  if (length === 1) return [...marks.keys()];
  const endpoints = [...marks].filter(([, rows]) => rows.reduce((n, r) => n+r.number, 0n) === 2n)
    .map(([w]) => w).sort((a,b) => a-b);
  assert.equal(endpoints.length, 2);
  const first = endpoints[0];
  if (length%2 === 0) {
    const local = [...marks].map(([w, rows]) => {
      const plus = rows.filter(r => r.h === 1).map(r => r.z);
      const small = Math.min(...plus);
      const large = Math.max(...plus);
      return { w, O: (large+small)/2, E: (large-small)/2 };
    });
    const delta = first-local.find(r => r.w === first).O;
    const edges = local.map(({w,O,E}) => {
      const odd = Math.abs(O+delta-w) === E;
      const even = Math.abs(delta-O+w) === E;
      assert(odd || even);
      if (delta) assert(odd !== even);
      return odd ? { w, a: `${O+delta-w},0`, b: `${O+delta},1` } : { w, a: `${O},1`, b: `${O-w},0` };
    });
    return walk(edges, '0,0', `${delta},0`, delta !== 0, first);
  }

  const delta = unmarked.find(r => r.h === 1).z;
  const edges = [...marks].map(([w, rows]) => {
    const plusTwo = rows.find(r => r.h === 2);
    if (plusTwo) {
      const gap = Math.abs(rows.find(r => r.h === 0).z);
      return { w, a: delta-(plusTwo.z+gap)/2, b: delta-(plusTwo.z-gap)/2 };
    }
    const values = rows.map(r => Math.abs(r.z));
    const a = (Math.max(...values)+Math.min(...values))/2;
    const b = (Math.max(...values)-Math.min(...values))/2;
    for (const x of [a, -a]) {
      for (const y of [b, -b]) {
        if (x+y === delta-w) return { w, a:x, b:y };
      }
    }
    throw new Error('Invalid signed pair');
  });
  return walk(edges, 0, 0, false, first);
}

function* permutations(available, prefix = []) {
  if (available.length === 0) yield prefix;
  for (const [i, w] of available.entries()) {
    yield* permutations([...available.slice(0,i), ...available.slice(i+1)], [...prefix,w]);
  }
}

function compare(word, records) {
  assert.deepEqual(reconstruct(records), word[0] < word.at(-1) ? word : word.toReversed());
}

let checked = 0;
let closedEven = 0;
for (let length = 1; length <= 7; length++) {
  const labels = Array.from({length}, (_, i) => i+1);
  for (const word of permutations(labels)) {
    if (word[0] > word.at(-1) || !isEligible(word)) continue;
    compare(word, profile(pathAdjacent(length), word, 3));
    if (length%2 === 0 && word.reduce((s,w,i) => s+(i%2 ? -w : w), 0) === 0) closedEven++;
    checked++;
  }
}
for (let length = 8; length <= 14; length++) {
  const word = Array.from({length}, (_, i) => i+1);
  compare(word, profile(pathAdjacent(length), word, 3));
  checked++;
}
assert(closedEven > 0);

let decoded = 0;
for (const word of [[1,2,3,4], [1,2,4,3]]) {
  const lambda = 29;
  const parts = word.map(w => lambda*((word.length+1)*w+1)+1);
  assert.equal(parts.reduce((s,a) => s+a, 0), 1570);
  const actual = specialization(parts, 3);
  compare(word, recoverThreeColorProfile(actual, lambda));
  decoded++;
}
console.log(JSON.stringify({checked, closedEven, decoded}));
