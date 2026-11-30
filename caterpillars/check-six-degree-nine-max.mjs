import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import { leadingTerms } from './check-four-long-spine.mjs';

const target = Array(6).fill(2);
const expected = leadingTerms(target);
assert.deepEqual(expected,[9,24,238]);
assert.deepEqual(specialization(target.map(e=>e+1)).slice(9,11),[24n,238n]);

function* fixedOrderVectors(length,remaining,prefix=[]) {
  if (prefix.length===length-1) {
    if (remaining>=1) yield [...prefix,remaining];
    return;
  }
  for (let e=Number(prefix.length===0);e<remaining;e++)
    yield* fixedOrderVectors(length,remaining-e,[...prefix,e]);
}

const report=[];
for (let length=7;length<=15;length++) {
  let tested=0, sameFirst=0;
  for (const leaves of fixedOrderVectors(length,18-length)) {
    tested++;
    const [degree,first,next]=leadingTerms(leaves);
    if (degree!==expected[0]||first!==expected[1]) continue;
    sameFirst++;
    assert.notEqual(next,expected[2]);
    const row=specialization(leaves.map(e=>e+1));
    assert.deepEqual(row.slice(9,11),[BigInt(first),BigInt(next)]);
  }
  report.push([length,tested,sameFirst]);
}
assert.deepEqual(report,[
  [7,5005,0],[8,6435,2],[9,6435,0],[10,5005,0],[11,3003,0],
  [12,1365,0],[13,455,0],[14,105,0],[15,15,0],
]);
console.log(JSON.stringify(report));
