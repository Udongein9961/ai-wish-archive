import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import {
  evaluate, integerLattice, leadingTerms, normalizedJet, quadraticCoefficients,
  rationalSystem, roots, signedJet, varianceDifference
} from './check-four-long-spine.mjs';
import { affinePairUnitLiftingPrime } from './leaf-exponent-lifting.mjs';
import { cubicQuadraticJet } from './cubic-quadratic-jet.mjs';
import { refineQuadraticChart } from './quadratic-affine-refinement.mjs';
import { checkNormalizedOmegaJet, normalizedOmegaFourth } from './five-spine-degree-five-small-jets.mjs';

const cutoff = 5, period = 12, bound = cutoff + period - 1;
const zero = n => Array(n).fill(0n);
const mod = (x,m) => (x%m+m)%m;
const vertices = [0,1,2,3,4,5];
const sites = a => vertices.filter(i => a[i]>=cutoff);
const sum = (a,b) => a+b;
const equal = (x,y) => x.every((f,i) => f.every((c,j) => c===y[i][j]));

function* expand(shape,position=0,partial=[]) {
  if (position===6) {
    yield partial;
    return;
  }
  const fixed = shape[position];
  if (fixed===null) {
    for(let i=position===0||position===5?1:0;i<=bound;i++)
      yield* expand(shape,position+1,[...partial,i]);
  } else yield* expand(shape,position+1,[...partial,fixed]);
}
const templates = [[null,0,null,0,null,null],[null,0,null,null,0,null],
  [1,null,1,null,0,null],[1,null,0,null,1,null]];
function lexRepresentative(x) {
  const y = x.toReversed(), p = x.findIndex((a,i)=>a!==y[i]);
  return p!==-1 && x[p]>y[p] ? y : x;
}

const words = [];
function listWords(w=[]) {
  if (w.length!==6) {
    for (let c=0;c<4;c++) if (c!==w.at(-1)) listWords([...w,c]);
    return;
  }
  words.push({power:w.reduce(sum),zero:vertices.filter(i=>w[i]===0),
    n1:vertices.filter(i=>w[i]!==1),n2:vertices.filter(i=>w[i]!==2)});
}
listWords();
const stencilCache = new Map();
const gather = (x,inds,initial=0n) => inds.reduce((v,i)=>v+x[i],initial);
function seventhStencil(rep) {
  const small=rep.map(v=>Math.min(cutoff,v));
  const key=small.join();
  if (!stencilCache.has(key)) {
    const result = words.flatMap(word=>{
      const rest=7-word.power-gather(small,word.zero,0);
      if(rest<0) return [];
      assert(rest<=2 && word.zero.every(i=>small[i]<cutoff));
      return [{rest,...word}];
    });
    stencilCache.set(key,result);
  }
  return stencilCache.get(key);
}
function seventh(x,terms) {
  return terms.reduce((answer,{rest,n1,n2})=>{
    if(rest===0) return answer+1n;
    const L=gather(x,n1);
    if(rest===1) return answer+L;
    return answer+L*(L-1n)/2n+gather(x,n2);
  },0n);
}

const finiteTables=[];
for(const [m,points] of [[7,[2,3,4,5]],[9,[2,3,4,5,6,7]],[13,[2,3,4,5,6,7,8,9,10,11]],[16,[2,3,4,5,6,7]]]){
  for(const q of points){
    const colors=[0,1,2,3].map(c=>q**c%m),total=colors.reduce(sum);
    let table=[colors];
    for(let n=1;n<=bound;n++)table.push(table[n-1].map((p,c)=>p*(total-colors[c])%m));
    finiteTables.push({m,table});
  }
}
function finiteValues(x) {
  return finiteTables.map(({m,table})=>{
    let state=table[x[0]];
    for(const n of x.slice(1)){
      const total=state.reduce(sum);
      state=table[n].map((v,c)=>v*(total-state[c])%m);
    }
    return state.reduce(sum)%m;
  });
}
function affineData(x,leading=leadingTerms(x)) {
  const cube=normalizedJet(x).flat(), unit=roots.map(r=>signedJet(x.map(BigInt),r));
  return { cube,unit,affine:[BigInt(x.reduce(sum)),BigInt(leading[2]),...cube.slice(4),...unit.flatMap(j=>j.slice(2,4))] };
}
function record(x,leading) {
  const {cube,unit,affine}=affineData(x,leading), seven=seventhStencil(x);
  const big=x.map(BigInt), mask=x.map(v=>v>=cutoff);
  const key=[leading[1],...cube.slice(0,4),...unit.flatMap(j=>j.slice(0,2)),
    ...affine.map(v=>mod(v,12n)),mod(seventh(big,seven),6n),
    mod(varianceDifference(big,zero(6)),12n),...finiteValues(x)].join();
  return {x,affine,key,seven,mask};
}
function leafForms(t,basis,dimension,offset) {
  return [t.x.map((r,i)=>{
    const row=t.mask[i]?basis[offset++].map(v=>v*BigInt(period)):zero(dimension+1);
    row[0]+=BigInt(r);
    return row;
  }),offset];
}
function invariants(t,x) {
  return [varianceDifference(x,zero(6)),seventh(x,t.seven),
    ...roots.flatMap(r=>signedJet(x,r).slice(4)),...cubicQuadraticJet(x,t.x,t.mask,4)];
}
const buckets=new Map(), seen=new Set();
const stats={types:0,keys:0,compared:0,integer:0,identical:0,lifted:0,refined:0,open:0};
for(const shape of templates)for(const candidate of expand(shape)){
  const x=lexRepresentative(candidate), label=x.join();
  if(seen.has(label))continue;
  seen.add(label);
  const leading=leadingTerms(x);
  if(leading[0]!==5)continue;
  const t=record(x,leading), bucket=buckets.get(t.key)??[];
  bucket.push(t);
  buckets.set(t.key,bucket);
  stats.types++;
}
stats.keys=buckets.size;
console.log(JSON.stringify({types:stats.types,keys:stats.keys}));
const outcomes={};
for(const bucket of buckets.values()){
  for(const t of bucket)t.system=[t.affine,sites(t.x).map(i=>
    affineData(t.x.with(i,t.x[i]+period)).affine.map((v,j)=>v-t.affine[j]))];
  for(let i=0;i<bucket.length;i++)for(let j=i;j<bucket.length;j++){
    const a=bucket[i],b=bucket[j];
    stats.compared++;
    const [status,rows,count]=rationalSystem(a.system,b.system);
    if(status!=='survived')continue;
    const lattice=integerLattice(rows,count);
    if(!lattice)continue;
    stats.integer++;
    const {basis,dimension}=lattice;
    const [x,offset]=leafForms(a,basis,dimension,0),[y]=leafForms(b,basis,dimension,offset);
    if(equal(x,y)||equal(x,y.toReversed())){stats.identical++;continue;}
    if(affinePairUnitLiftingPrime(a.x,x,y)||affinePairUnitLiftingPrime(a.x,x,y.toReversed())){
      stats.lifted++;
      continue;
    }
    const elim = refineQuadraticChart(x,y,{
      lowerLeft:a.x,lowerRight:b.x,invariantDifference:(u,v)=>{
        const U=invariants(a,u), V=invariants(b,v);
        return U.map((c,k)=>c-V[k]);
      },
    });
    for(const [reason,total] of Object.entries(elim.outcomes))outcomes[reason]=(outcomes[reason]??0)+total;
    if(elim.proved) stats.refined++;
    else throw new Error('Unresolved six-spine degree-five pair '+a.x+' vs '+b.x);
  }
}
assert.deepEqual(stats,{types:111095,keys:79553,compared:153866,integer:111559,identical:109556,
  lifted:1622,refined:381,open:0});
assert.deepEqual(outcomes,{identity:1260,noIntegerAffine:47,negative:4});

let checks=0;
for(const bucket of buckets.values()){
  for(const t of bucket){
    const leaves=t.x.map((n,i)=>n+(t.mask[i]?period*((checks+i)%3):0));
    const p=specialization(leaves.map(e=>e+1));
    const [minimum,fifth,sixth]=leadingTerms(leaves), big=leaves.map(BigInt);
    assert.equal(minimum,5);
    assert.deepEqual(p.slice(5,8),[BigInt(fifth),BigInt(sixth),seventh(big,t.seven)]);
    checkNormalizedOmegaJet(leaves,p);
    assert.deepEqual(cubicQuadraticJet(big,t.x,t.mask),normalizedOmegaFourth(leaves,big));
    const variables=sites(t.x);
    for(const [k,value] of affineData(leaves).affine.entries()){
      const predicted=t.affine[k]+variables.reduce((v,i,j)=>
        v+BigInt((checks+i)%3)*t.system[1][j][k],0n);
      assert.equal(value,predicted);
    }
    checks++;
  }
  if(checks>=118)break;
}
console.log(JSON.stringify({stats,outcomes,checks}));
