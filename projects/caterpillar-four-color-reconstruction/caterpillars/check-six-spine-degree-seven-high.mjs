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
const strengths=process.argv.length>2 ? process.argv.slice(2).map(Number) :
  Array.from({length:10},(_,i)=>i+5);
assert(strengths.every(n=>Number.isInteger(n)&&n>=3&&n<=14));
const accepted=new Set(strengths);
const mod=(n,m)=>(n%m+m)%m;

const additionalFields=[[9,2],[9,4],[9,5],[16,3],[16,5],[16,7]];
const fieldTables=additionalFields.map(([m,q])=>{
  const colors=[0,1,2,3].map(i=>q**i%m);
  const total=colors.reduce((sum,c)=>sum+c,0);
  const table=[colors];
  for (let j=1;j<cutoff+period;j++) {
    table.push(table[j-1].map((x,c)=>x*((total-colors[c])%m)%m));
  }
  return table;
});
function fieldFingerprint(leaves) {
  return fieldTables.map((table,i)=>{
    const modulus=additionalFields[i][0];
    let state=table[leaves[0]];
    for (const n of leaves.slice(1)) {
      const total=state.reduce((a,b)=>a+b,0);
      state=table[n].map((x,j)=>x*(total-state[j])%modulus);
    }
    return state.reduce((a,b)=>a+b,0)%modulus;
  });
}

function isCanonical(leaves) {
  const i=leaves.findIndex((e,j)=>e!==leaves[5-j]);
  return i<0||leaves[i]<leaves[5-i];
}
function* tags(prefix=[]) {
  if (prefix.length===6) {
    const [degree,coefficient]=leadingTerms(prefix);
    if (degree===7) assert(coefficient>=1&&coefficient<=14);
    if (degree===7&&accepted.has(coefficient)) yield prefix;
    return;
  }
  const end=prefix.length===0||prefix.length===5;
  for (let e=Number(end);e<=5;e++) yield* tags([...prefix,e]);
}
function* representatives(tag,index=0,prefix=[]) {
  if (index===6) {
    if (isCanonical(prefix)) yield prefix;
    return;
  }
  if (tag[index]<5) {
    yield* representatives(tag,index+1,[...prefix,tag[index]]);
    return;
  }
  for (let r=5;r<cutoff+period;r++) yield* representatives(tag,index+1,[...prefix,r]);
}

const stencilCache=new Map();
function stencilOf(leaves) {
  const floor=leaves.map(e=>Math.min(e,cutoff));
  const key=floor.join();
  if (!stencilCache.has(key)) stencilCache.set(key,wordsThrough(floor,9));
  const stencil=stencilCache.get(key);
  assert(stencil.every(({word})=>word.every((color,i)=>color!==0||floor[i]<cutoff)));
  return stencil;
}
function comparison(leaves,stencil) {
  const e=leaves.map(BigInt), low=coefficientsThrough(stencil,e,9);
  const cubic=normalizedJet(leaves).flat();
  const jets=roots.map(root=>signedJet(e,root));
  const affine=[e.reduce((sum,n)=>sum+n,0n),low[8],...cubic.slice(4),
    ...jets.flatMap(jet=>jet.slice(2,4))];
  return {e,low,cubic,jets,affine};
}

const buckets=new Map(), typeCounts={};
for (const tag of tags()) for (const leaves of representatives(tag)) {
  const stencil=stencilOf(leaves);
  const {e,low,cubic,jets,affine}=comparison(leaves,stencil);
  const lead=Number(low[7]);
  assert(low.slice(0,7).every(n=>n===0n)&&accepted.has(lead));
  typeCounts[lead]=(typeCounts[lead]??0)+1;
  const key=[lead,mod(varianceDistance(e,6),24n),low[9]%6n,...affine.map(n=>mod(n,12n)),
    ...cubic.slice(0,4),...jets.flatMap(jet=>jet.slice(0,2)),...fieldValues(leaves),...fieldThirteen(leaves),
    ...fieldFingerprint(leaves)].join();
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
  return [coefficientsThrough(p.stencil,leaves,9)[9],
    ...cubicQuadraticJet(leaves,p.leaves,p.free,4),...cubicQuadraticJet(leaves,p.leaves,p.free,5),
    ...roots.flatMap(root=>signedJet(leaves,root).slice(4))];
}
function tenthIfStable(p) {
  if (p.tenth===undefined) {
    const stencil=wordsThrough(p.leaves,10);
    p.tenth=stencil.every(({word})=>word.every((c,i)=>c!==0||!p.free[i]))?stencil:null;
  }
  return p.tenth;
}
function thirdHomogeneousPart(stencil,forms) {
  const length=forms[0].length-1, coefficients=Array(length**3).fill(0n);
  for (const {weight,word} of stencil) {
    if (weight!==7) continue;
    const slopes=Array(length).fill(0n);
    for (const [i,c] of word.entries()) {
      if (c!==1) for (let j=0;j<length;j++) slopes[j]+=forms[i][j+1];
    }
    for (let i=0;i<length;i++) for (let j=0;j<length;j++) for (let k=0;k<length;k++) {
      coefficients[(i*length+j)*length+k]+=slopes[i]*slopes[j]*slopes[k];
    }
  }
  return coefficients;
}

const stats={keys:buckets.size,compared:0,rational:0,integer:0,identical:0,lifted:0,refined:0,
  tenthAvailable:0,proofLeaves:{},remaining:{}};
const allTypeCounts={3:149808,4:283097,5:15647,6:78680,7:7276,8:8555,
  9:4546,10:946,11:45,12:287,13:30,14:3};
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
    const leftTenth=tenthIfStable(X),rightTenth=tenthIfStable(Y);
    let tenth=false;
    if (leftTenth&&rightTenth) {
      const leftPart=thirdHomogeneousPart(leftTenth,x),rightPart=thirdHomogeneousPart(rightTenth,y);
      tenth=leftPart.every((n,j)=>n===rightPart[j]);
      if (tenth) stats.tenthAvailable++;
    }
    const result=refineQuadraticChart(x,y,{
      lowerLeft:X.leaves,lowerRight:Y.leaves,
      invariantDifference:(a,b)=>{
        const left=quadratics(a,X),right=quadratics(b,Y);
        const result=[varianceDifference(a,b),...left.map((n,k)=>n-right[k])];
        if (tenth) result.push(coefficientsThrough(leftTenth,a,10)[10]-coefficientsThrough(rightTenth,b,10)[10]);
        return result;
      },
      extraObstruction:(a,b,p)=>Boolean(lift(a,b)||chartLiftingObstruction(a,b,period,p))
    });
    for (const [key,n] of Object.entries(result.outcomes)) {
      stats.proofLeaves[key]=(stats.proofLeaves[key]??0)+n;
    }
    if (result.proved) stats.refined++;
    else {
      stats.remaining[X.lead]=(stats.remaining[X.lead]??0)+1;
      if (stats.remaining[X.lead]<=8) console.dir({
        X:X.leaves,Y:Y.leaves,unresolved:result.remainders.map(({x,y})=>({x,y}))
      },{depth:6});
    }
  }
}

let directChecks=0;
for (const bucket of buckets.values()) {
  if (directChecks===64) break;
  const {leaves,stencil}=bucket[0];
  const actual=specialization(leaves.map(e=>e+1));
  assert.deepEqual(actual.slice(0,10),coefficientsThrough(stencil,leaves.map(BigInt),9));
  assert.equal(actual[10],coefficientsThrough(wordsThrough(leaves,10),leaves.map(BigInt),10)[10]);
  assert.deepEqual(fieldFingerprint(leaves),additionalFields.map(([m,q])=>Number(
    actual.reduceRight((a,b)=>(BigInt(q)*a+b)%BigInt(m),0n))));
  directChecks++;
}
console.log({typeCounts,...stats,directChecks});
assert.deepEqual(stats.remaining,{});
