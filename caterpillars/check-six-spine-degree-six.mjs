import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import { fieldValues, integerLattice, leadingTerms, normalizedJet, rationalSystem, roots, signedJet,
  varianceDifference, varianceDistance } from './check-four-long-spine.mjs';
import { affinePairUnitLiftingPrime } from './leaf-exponent-lifting.mjs';
import { chartLiftingObstruction } from './leaf-exponent-chart-lifting.mjs';
import { refineQuadraticChart } from './quadratic-affine-refinement.mjs';
import { cubicQuadraticJet } from './cubic-quadratic-jet.mjs';
import { equalForms } from './check-five-spine-low-degree.mjs';
import { coefficientsThrough, fieldThirteen, wordsThrough } from './six-spine-coefficient-data.mjs';

const cutoff=6, period=12;
const strengths=process.argv.length>2 ? process.argv.slice(2).map(Number) : [3,4,5,6,7,8];
assert(strengths.every(n=>Number.isInteger(n)&&n>=1&&n<=8));
const accepted=new Set(strengths);
const mod=(n,m)=>(n%m+m)%m;

function comparison(leaves,stencil) {
  const e=leaves.map(BigInt), low=coefficientsThrough(stencil,e,8);
  const cubic=normalizedJet(leaves).flat();
  const jets=roots.map(root=>signedJet(e,root));
  const affine=[e.reduce((sum,n)=>sum+n,0n),low[7],...cubic.slice(4),
    ...jets.flatMap(jet=>jet.slice(2,4))];
  return {e,low,cubic,jets,affine};
}

function isCanonical(leaves) {
  const index=leaves.findIndex((e,i)=>e!==leaves[5-i]);
  return index<0 || leaves[index]<leaves[5-index];
}
function* tags(prefix=[]) {
  if (prefix.length===6) {
    const [degree,coefficient]=leadingTerms(prefix);
    if (degree===6) assert(coefficient>=1&&coefficient<=8);
    if (degree===6&&accepted.has(coefficient)) yield prefix;
    return;
  }
  const end=prefix.length===0||prefix.length===5;
  for (let e=Number(end);e<=4;e++) yield* tags([...prefix,e]);
}
function* representatives(tag,index=0,prefix=[]) {
  if (index===6) {
    if (isCanonical(prefix)) yield prefix;
    return;
  }
  if (tag[index]<4) {
    yield* representatives(tag,index+1,[...prefix,tag[index]]);
    return;
  }
  for (let r=4;r<cutoff+period;r++) yield* representatives(tag,index+1,[...prefix,r]);
}

const stencilBySmallCounts=new Map();
function stencilOf(leaves) {
  const floor=leaves.map(e=>Math.min(e,cutoff));
  const key=floor.join();
  if (!stencilBySmallCounts.has(key)) stencilBySmallCounts.set(key,wordsThrough(floor,8));
  return stencilBySmallCounts.get(key);
}

const buckets=new Map(), typeCounts={};
for (const tag of tags()) for (const leaves of representatives(tag)) {
  const stencil=stencilOf(leaves);
  const {e,low,cubic,jets,affine}=comparison(leaves,stencil);
  const lead=Number(low[6]);
  assert(low.slice(0,6).every(n=>n===0n)&&accepted.has(lead));
  typeCounts[lead]=(typeCounts[lead]??0)+1;
  const key=[lead,mod(varianceDistance(e,6),24n),low[8]%6n,...affine.map(n=>mod(n,12n)),
    ...cubic.slice(0,4),...jets.flatMap(jet=>jet.slice(0,2)),...fieldValues(leaves),...fieldThirteen(leaves)].join();
  const item={leaves,stencil,affine,lead,free:leaves.map(n=>n>=cutoff)};
  const bucket=buckets.get(key)??[];
  bucket.push(item);
  buckets.set(key,bucket);
}

function columns(p) {
  return p.columns??=[p.affine,p.leaves.flatMap((n,i)=>n<cutoff?[]:
    [comparison(p.leaves.with(i,n+period),p.stencil).affine.map((v,j)=>v-p.affine[j])])];
}
function forms(p,basis,offset,dimension) {
  return [p.leaves.map(e=>{
    const row=e<cutoff?Array(dimension+1).fill(0n):basis[offset++].map(value=>12n*value);
    row[0]+=BigInt(e);
    return row;
  }),offset];
}
function quadratics(leaves,p) {
  return [coefficientsThrough(p.stencil,leaves,8)[8],
    ...cubicQuadraticJet(leaves,p.leaves,p.free,4),...cubicQuadraticJet(leaves,p.leaves,p.free,5),
    ...roots.flatMap(root=>signedJet(leaves,root).slice(4))];
}

const stats={keys:buckets.size,compared:0,rational:0,integer:0,identical:0,lifted:0,refined:0,
  proofLeaves:{},remaining:{}};
const allTypeCounts={1:155408,2:234465,3:19409,4:9172,5:833,6:378,7:46,8:2};
assert.deepEqual(typeCounts,Object.fromEntries(strengths.map(n=>[n,allTypeCounts[n]])));
for (const items of buckets.values()) {
  for (let i=0;i<items.length;i++) for (let j=i;j<items.length;j++) {
    stats.compared++;
    const X=items[i],Y=items[j];
    const [status,rows,count]=rationalSystem(columns(X),columns(Y));
    if (status!=='survived') continue;
    stats.rational++;
    const lattice=integerLattice(rows,count);
    if (!lattice) continue;
    stats.integer++;
    const {basis,dimension}=lattice;
    const [x,offset]=forms(X,basis,0,dimension);
    const [y]=forms(Y,basis,offset,dimension);
    if (equalForms(x,y)||equalForms(x,y.toReversed())) {
      stats.identical++;
      continue;
    }
    const lift=(a,b)=>affinePairUnitLiftingPrime(X.leaves,a,b)||
      affinePairUnitLiftingPrime(X.leaves,a,b.toReversed());
    if (lift(x,y)) {
      stats.lifted++;
      continue;
    }
    const result=refineQuadraticChart(x,y,{
      lowerLeft:X.leaves,lowerRight:Y.leaves,
      invariantDifference:(a,b)=>{
        const left=quadratics(a,X),right=quadratics(b,Y);
        return [varianceDifference(a,b),...left.map((n,k)=>n-right[k])];
      },
      extraObstruction:(a,b,p)=>Boolean(lift(a,b)||chartLiftingObstruction(a,b,period,p))
    });
    for (const [key,n] of Object.entries(result.outcomes)) {
      stats.proofLeaves[key]=(stats.proofLeaves[key]??0)+n;
    }
    if (result.proved) stats.refined++;
    else {
      stats.remaining[X.lead]=(stats.remaining[X.lead]??0)+1;
      if (stats.remaining[X.lead]<=4) {
        console.dir({X:X.leaves,Y:Y.leaves,unresolved:result.remainders.map(({x,y})=>({x,y}))},{depth:5});
      }
    }
  }
}

let directChecks=0;
for (const bucket of buckets.values()) {
  if (directChecks===64) break;
  const {leaves,stencil}=bucket[0];
  const actual=specialization(leaves.map(e=>e+1));
  assert.deepEqual(actual.slice(0,9),coefficientsThrough(stencil,leaves.map(BigInt),8));
  assert.deepEqual(fieldThirteen(leaves),[2n,3n,4n,5n,6n,7n,8n].map(q=>Number(
    actual.reduceRight((a,b)=>(q*a+b)%13n,0n))));
  directChecks++;
}
console.log({typeCounts,...stats,directChecks});
assert.deepEqual(stats.remaining,{});
