import assert from 'node:assert/strict';
import {readFileSync,writeFileSync} from 'node:fs';
import {performance} from 'node:perf_hooks';
import {gramConflict, minimumDeletion, pairScan, parity, q, spectrumPlan} from './gram.mjs';

// Standard induced-P3 branching on an explicit graph, including construction.
function explicitGraphSearch(labels,coeffs,n,k) {
  const id = new Map(labels.map((u,i) => [u,i]));
  const adj = labels.map(u => Uint8Array.from(labels,v => 1-q(u ^ v,n)));
  function witness(remaining) {
    const ids = remaining.map(u => id.get(u)), done = new Set();
    for (const a of ids) {
      if (done.has(a)) continue;
      for (const b of ids) {
        if (!adj[a][b]) continue;
        for (const c of ids)
          if (adj[a][c] !== adj[b][c]) return [labels[a],labels[b],labels[c]];
        done.add(b);
      }
    }
    return null;
  }
  return minimumDeletion(labels,coeffs,n,k,witness);
}

// Independent feasibility check from all-pairs span and its commutator form.
function feasible(labels,n) {
  const rows = pairScan(labels,n).rows();
  return rows.every(a => rows.every(b =>
    parity(((a >>> n) & b) ^ ((b >>> n) & a)) === 0));
}
function brute(labels,coeffs,n,k,check=feasible) {
  let best = Infinity, visits = 0;
  const order = labels.map((u,i) => i).sort((i,j) => Math.abs(coeffs[i])-Math.abs(coeffs[j]));
  function search(active,start,depth,cost) {
    if (cost >= best) return;
    visits++;
    if (check(active,n)) {
      best = cost;
      return;
    }
    if (depth === k) return;
    for (let j = start; j < order.length; j++) {
      const idx = order[j];
      search(active.filter(u => u !== labels[idx]),j+1,depth+1,cost+Math.abs(coeffs[idx]));
    }
  }
  search(labels,0,0,0);
  return {cost:Number.isFinite(best) ? best : null,visits};
}
let state = 314159265;
function next() {
  state ^= state << 13;
  state ^= state >>> 17;
  state ^= state << 5;
  return state >>> 0;
}
const summary = {cases:0,feasible:0,infeasible:0,seed:state};
const triples = [];
for (let a = 0; a < 16; a++) {
  for (let b = 0; b < a; b++) {
    for (let c = 0; c < b; c++) {
      if (q(a^b,2)+q(a^c,2)+q(b^c,2) === 1) triples.push((1<<a)|(1<<b)|(1<<c));
    }
  }
}
const tripleSet = new Set(triples);
const census = {supports:65536,commuting:0,noncommuting:0};
for (let mask = 0; mask < 65536; mask++) {
  const labels = Array.from({length:16},(_,i) => i).filter(i => mask & (1 << i));
  const hasPath = triples.some(p => (mask & p) === p);
  assert.equal(feasible(labels,2),!hasPath);
  const path = gramConflict(labels,2);
  assert.equal(Boolean(path),hasPath);
  if (path) {
    const bits = path.reduce((s,u) => s | (1 << u),0);
    assert(tripleSet.has(bits) && (bits & mask) === bits);
    census.noncommuting++;
  } else census.commuting++;
}
for (let i = 0; i < 500; i++) {
  const n = 2 + next()%3, m = 4+next()%8, k = next()%3;
  const set = new Set();
  while (set.size < m) set.add(next()%(1 << (2*n)));
  const labels = [...set], coeffs = labels.map(() => 1 + next()%7);
  const a = minimumDeletion(labels,coeffs,n,k);
  const b = brute(labels,coeffs,n,k);
  assert.equal(a.best?.cost ?? null,b.cost);
  assert.equal(explicitGraphSearch(labels,coeffs,n,k).best?.cost ?? null,b.cost);
  if (a.best) {
    assert(a.best.removed.length <= k);
    assert(feasible(labels.filter(u => !a.best.removed.includes(u)),n));
    summary.feasible++;
  } else summary.infeasible++;
  summary.cases++;
}
const input = JSON.parse(readFileSync(new URL('./results.json',import.meta.url)));
function compare(labels,coeffs,n,k) {
  const restricted = minimumDeletion(labels,coeffs,n,k);
  const exhaustive = brute(labels,coeffs,n,k);
  const graphSearch = explicitGraphSearch(labels,coeffs,n,k);
  assert.equal(restricted.best?.cost ?? null,exhaustive.cost);
  assert.equal(graphSearch.best?.cost ?? null,exhaustive.cost);
  const keep = labels.map((_,i) => i).filter(i => !restricted.best.removed.includes(labels[i]));
  const plan = spectrumPlan(keep.map(i => labels[i]),n);
  return {k,restricted,exhaustive,graphSearch,values:[...plan.evaluate(keep.map(i => coeffs[i]))],
    multiplicity:plan.multiplicity};
}
const h = input.spectral.hydrogen;
const h2 = compare(h.labels,h.coeffsTimes10000,2,2);
const hidden = input.spectral.denseFixtures.find(x => x.n === 10);
// Inject a heavier term than any original term. It cannot be picked just
// by deleting the smallest coefficient. Candidate label is deterministic.
let extra = 0;
while (hidden.labels.includes(extra) || feasible([...hidden.labels,extra],hidden.n)) extra++;
const labels = [...hidden.labels,extra], coeffs = [...hidden.coeffs,8];
const repaired = compare(labels,coeffs,hidden.n,1);
assert.deepEqual(repaired.restricted.best.removed,[extra]);
function times(fn) {
  fn();
  return Array.from({length:7},() => {
    const start = performance.now();
    fn();
    return performance.now()-start;
  });
}
const sample = {seed:hidden.seed,n:hidden.n,extra,extraCoeff:8,m:labels.length,
  ...repaired,searchMs:times(() => minimumDeletion(labels,coeffs,hidden.n,1)),
  explicitGraphMs:times(() => explicitGraphSearch(labels,coeffs,hidden.n,1)),
  bruteMs:times(() => brute(labels,coeffs,hidden.n,1)),
  sameOracleBruteMs:times(() => brute(labels,coeffs,hidden.n,1,(s,n) => !gramConflict(s,n)))};
const result = {summary,census,h2,sample};
writeFileSync(new URL('./repair-results.json',import.meta.url),JSON.stringify(result,null,2)+'\n');
console.log(JSON.stringify({summary,h2,nodes:sample.restricted.nodes,bruteVisits:sample.exhaustive.visits}));
