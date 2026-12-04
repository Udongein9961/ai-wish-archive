import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import { integerLattice, rationalSystem, varianceDifference } from './check-four-long-spine.mjs';
import { comparisonData, cutoff, equalForms, leafForms, modularObstruction, period,
  rankOneCertificate, variableSites } from './check-five-spine-low-degree.mjs';

function affineData(leaves) {
  const { key,affine } = comparisonData(leaves);
  const sixth = specialization(leaves.map(n => n+1))[6];
  return { key,affine:[...affine,sixth] };
}

const buckets = new Map();
const maximum = cutoff+period-1;
for (let a=1;a<=maximum;a++) for (let c=0;c<=maximum;c++) for (let e=1;e<=maximum;e++) {
  const leaves = [a,0,c,1,e];
  const { key,affine } = affineData(leaves);
  const slopes = variableSites(leaves).map(i => {
    const shifted = leaves.slice();
    shifted[i] += period;
    return affineData(shifted).affine.map((x,j) => x-affine[j]);
  });
  const bucket = buckets.get(key) ?? [];
  bucket.push({ leaves,system:[affine,slopes] });
  buckets.set(key,bucket);
}

const lastCrossCases = [];
const stats = { types:3600,keys:buckets.size,compared:0,rational:0,integral:0,identity:0,
  modular:0,inconsistent:0,negative:0,noninteger:0,varianceAfterDividing:0 };
for (const bucket of buckets.values()) {
  for (let i=0;i<bucket.length;i++) for (let j=i;j<bucket.length;j++) {
    const { leaves:left,system:A } = bucket[i], { leaves:right,system:B } = bucket[j];
    stats.compared++;
    const [status,rows,count] = rationalSystem(A,B);
    if (status !== 'survived') continue;
    stats.rational++;
    const lattice = integerLattice(rows,count);
    if (!lattice) continue;
    stats.integral++;
    const { basis,dimension } = lattice;
    const [x,offset] = leafForms(left,basis,0);
    const [y] = leafForms(right,basis,offset);
    if (equalForms(x,y)) {
      stats.identity++;
    } else if (i===j) {
      const outcome = rankOneCertificate(left,x,y,dimension,false);
      assert(['inconsistent','negative','noninteger'].includes(outcome));
      stats[outcome]++;
    } else if (modularObstruction(x,y,dimension) !== undefined) {
      stats.modular++;
    } else {
      assert.deepEqual(x[0],y[0]);
      assert.equal(x[0][0]%3n,1n);
      assert(x[0].slice(1).every(n => n%3n===0n));
      assert(left[2] === 3 && right[2] === 15);
      assert.deepEqual(x[2],[3n,...Array(dimension).fill(0n)]);
      lastCrossCases.push([left[0],left[4]]);
      stats.varianceAfterDividing++;
    }
  }
}
assert.deepEqual(lastCrossCases,[[1,4],[1,10],[7,4],[7,10],[13,4],[13,10]]);
assert.deepEqual(stats,{types:3600,keys:848,compared:13073,rational:5726,integral:3693,identity:3456,
  modular:87,inconsistent:102,negative:30,noninteger:12,varianceAfterDividing:6});

let varianceChecks = 0;
for (const a of [1n,7n,13n,25n]) for (const nextEnd of [4n,10n,22n]) for (const k of [12n,24n,36n]) {
  const left = [a,0n,3n,1n,nextEnd+k], right = [a,0n,3n+k,1n,nextEnd];
  assert.equal(varianceDifference(right,left),16n*k*(a-9n*nextEnd+33n));
  varianceChecks++;
}
console.log({...stats,varianceChecks});
