import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import { leadingTerms, verify } from './check-four-long-spine.mjs';

const path=Array.from({length:14},(_,i)=>Number(i===0 || i===13));
const expected=[23,21,19,17,15,13,11];
for(const [i,next] of expected.entries()) {
  const leaves=path.with(2*i,path[2*i]+1);
  assert.deepEqual(leadingTerms(leaves),[8,1,next]);
  const full=specialization(leaves.map(n=>n+1));
  assert.equal(full.findIndex(n=>n!==0n),8);
  assert.deepEqual(full.slice(8,10),[1n,BigInt(next)]);
}

const stats=verify(14,{
  shorterLength:6, minimum:8, maximum:8, cutoff:6, refineKey:true, leadingCoefficient:1,
  shortTemplates:[[1,-1,-1,-1,-1,-1]],
  longTemplates:[[-1,0,-1,0,-1,0,-1,0,-1,0,0,0,0,1]]
});
assert.equal(stats.shorterTypes,81_000);
assert.equal(stats.longerTypes,228_095);
assert.equal(stats.affineComparisons,0);
console.log(JSON.stringify({degree:8,minimumDeviations:expected,...stats}));
