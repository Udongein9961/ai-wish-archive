import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import { fieldValues, integerLattice, normalizedJet, rationalSystem, roots, signedJet }
  from './check-four-long-spine.mjs';
import { equalForms } from './check-five-spine-low-degree.mjs';
import { wordsThrough,coefficientsThrough,fieldThirteen } from './six-spine-coefficient-data.mjs';

const cutoff = 6, period = 12;
function measurements(leaves,stencil) {
  const big = leaves.map(BigInt);
  const low = coefficientsThrough(stencil,big,7);
  const cube = normalizedJet(leaves).flat();
  const jets = roots.map(root=>signedJet(big,root));
  const affine = [big.reduce((a,b)=>a+b,0n),low[6],...cube.slice(4),
    ...jets.flatMap(jet=>jet.slice(2,4))];
  return {low,cube,jets,affine};
}
function forms(profile,basis,start,dimension) {
  return [profile.leaves.map(e=>{
    const out = e<cutoff ? Array(dimension+1).fill(0n) : basis[start++].map(c=>12n*c);
    out[0]+=BigInt(e);
    return out;
  }),start];
}
const buckets = new Map();
let types = 0;
for (let a=1;a<cutoff+period;a++) for (let c=0;c<cutoff+period;c++) {
  for (let e=0;e<cutoff+period;e++) {
    const leaves = [a,0,c,0,e,1];
    const stencil = wordsThrough(leaves,7);
    const {low,cube,jets,affine} = measurements(leaves,stencil);
    assert.equal(low[4],a+c+e===1 ? 2n : 1n);
    const key = [low[4],low[5],low[7]%6n,...affine.map(n=>((n%12n)+12n)%12n),
      ...cube.slice(0,4),...jets.flatMap(jet=>jet.slice(0,2)),
      ...fieldValues(leaves),...fieldThirteen(leaves)].join();
    const item = {leaves,stencil,affine};
    const bucket = buckets.get(key) ?? [];
    bucket.push(item);
    buckets.set(key,bucket);
    types++;
  }
}
function columns(profile) {
  return profile.columns ??= [profile.affine,profile.leaves.flatMap((n,i)=>n<cutoff ? [] :
    [measurements(profile.leaves.with(i,n+period),profile.stencil).affine.map((x,j)=>x-profile.affine[j])])];
}

const stats = {types,keys:buckets.size,compared:0,rational:0,integer:0,identical:0};
const emptyCrossGrids = [];
for (const bucket of buckets.values()) {
  for (let i=0;i<bucket.length;i++) for (let j=i;j<bucket.length;j++) {
    stats.compared++;
    const X = bucket[i], Y = bucket[j];
    const [status,rows,count] = rationalSystem(columns(X),columns(Y));
    if (status!=='survived') continue;
    stats.rational++;
    const lattice=integerLattice(rows,count);
    if (!lattice) {
      const centerRow=Array(count+1).fill(0n);
      centerRow[0]=-1n;
      centerRow[2]=2n;
      centerRow[count-(Y.leaves[4]>=cutoff ? 1 : 0)]=-2n;
      assert(rows.some(([,row])=>row.every((n,k)=>n===centerRow[k])));
      emptyCrossGrids.push([X.leaves,Y.leaves]);
      continue;
    }
    stats.integer++;
    const {basis,dimension}=lattice;
    const [x,offset] = forms(X,basis,0,dimension);
    const [y] = forms(Y,basis,offset,dimension);
    assert(equalForms(x,y), `distinct candidates in an integer grid: ${X.leaves} / ${Y.leaves}`);
    stats.identical++;
  }
}

let directChecks=0;
for (let n=0;n<60;n++) {
  const leaves = [1+n%13,0,(n*n+3*n)%19,0,(5*n+2)%23,1];
  const rows = specialization(leaves.map(e=>e+1));
  assert.deepEqual(rows.slice(0,8),coefficientsThrough(wordsThrough(leaves,7),leaves.map(BigInt),7));
  assert.deepEqual(fieldThirteen(leaves),[2n,3n,4n,5n,6n,7n,8n].map(q=>Number(
    rows.reduceRight((a,b)=>(q*a+b)%13n,0n))));
  directChecks++;
}
console.log({...stats,directChecks});
assert.deepEqual(stats,{types:5508,keys:3343,compared:8958,rational:5510,integer:5508,identical:5508});
assert.deepEqual(emptyCrossGrids,[5,17].map(e=>[[8,0,9,0,e,1],[14,0,15,0,e,1]]));
