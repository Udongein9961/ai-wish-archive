import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import { evaluate, integerLattice, leadingTerms, normalizedJet, quadraticCoefficients,
  rationalSystem, roots, signedJet, varianceDifference } from './check-four-long-spine.mjs';
import { affinePairUnitLiftingPrime } from './leaf-exponent-lifting.mjs';
import { chartLiftingObstruction } from './leaf-exponent-chart-lifting.mjs';
import { cubicQuadraticJet } from './cubic-quadratic-jet.mjs';
import { addEquation, substitute } from './verify-seven-mark-energy.mjs';
import { refineQuadraticChart } from './quadratic-affine-refinement.mjs';
import { coefficientsThrough, fieldThirteen, wordsThrough } from './six-spine-coefficient-data.mjs';

const cutoff = 6, period = 6;
const select = Number(process.argv[2]??1);
const totalResidue = process.argv[3]===undefined ? null : Number(process.argv[3]);
assert([1,2].includes(select));
assert(totalResidue===null||Number.isInteger(totalResidue)&&totalResidue>=0&&totalResidue<6);
const zero = n => Array(n).fill(0n);
const mod = (x,m) => (x%m+m)%m;
const sum = (a,b) => a+b;
const equals = (a,b) => a.every((row,i)=>row.every((v,j)=>v===b[i][j]));
const sites = x => x.flatMap((v,i)=>v>=cutoff?[i]:[]);

function* vectors(max, prefix = []) {
  if(prefix.length===6){
    yield prefix;
    return;
  }
  for(let x=(prefix.length===0||prefix.length===5?1:0);x<=max;x++)
    yield* vectors(max,[...prefix,x]);
}
function* liftRepresentative(x, pos=0, prefix=[]) {
  if(pos===6) {
    if(x.some((v,i)=>v!==x[5-i])||canonical(prefix)) yield prefix;
    return;
  }
  for(let r=x[pos];r<x[pos]+(x[pos]===cutoff?period:1);r++)
    yield* liftRepresentative(x,pos+1,[...prefix,r]);
}
function canonical(x) {
  const mismatch=x.findIndex((v,i)=>v!==x[5-i]);
  return mismatch<0||x[mismatch]<x[5-mismatch];
}

const tables=[];
for(const [m,qs] of [[7,[2,3,4,5]],[9,[2,3,4,5,6,7]]]){
  for(const q of qs){
    const values=[0,1,2,3].map(c=>q**c%m), total=values.reduce(sum);
    const t=[values];
    for(let n=1;n<cutoff+period;n++)t.push(t[n-1].map((v,c)=>v*(total-values[c])%m));
    tables.push({m,q,t});
  }
}

function checkCubic(leaves,polynomial) {
  const none=[0n,0n], one=[1n,0n];
  const plus=([a,b],[c,d])=>[a+c,b+d];
  const times=([a,b],[c,d])=>[a*c-b*d,a*d+b*c-b*d];
  const constant=c=>[c,none,none,none,none,none];
  const q=[[0n,1n],[1n,-1n],none,none,none,none];
  const product=(a,b)=>a.map((_,i)=>a.slice(0,i+1).reduce((s,c,j)=>plus(s,times(c,b[i-j])),none));
  const q2=product(q,q), q3=product(q2,q), G=q2.map((p,i)=>plus(plus(p,q3[i]),i===0?one:none));
  let denominator=constant(one);
  for(let i=0;i<leaves.reduce(sum);i++)denominator=product(denominator,G);
  const raw=polynomial.reduceRight((p,c)=>{
    const out=product(p,q);
    out[0]=plus(out[0],[c,0n]);
    return out;
  },constant(none));
  const big=leaves.map(BigInt), free=leaves.map(e=>e>=cutoff);
  const expected=[...normalizedJet(leaves),
    cubicQuadraticJet(big,leaves,free,4),cubicQuadraticJet(big,leaves,free,5)];
  assert.deepEqual(product(expected,denominator),raw);
}

function checkSigned(leaves,polynomial) {
  const phases=[[1n,0n],[0n,1n],[-1n,0n],[0n,-1n]];
  for(let r=0;r<2;r++){
    const expected=zero(6);
    for(const [n,c] of polynomial.entries()){
      const N=BigInt(n), binomials=[1n,N,N*(N-1n)/2n];
      for(let j=0;j<=Math.min(2,n);j++){
        const p=phases[((2-r)*(n-j))%4];
        expected[2*j]+=c*binomials[j]*p[0];
        expected[2*j+1]+=c*binomials[j]*p[1];
      }
    }
    assert.deepEqual(signedJet(leaves.map(BigInt),roots[r]),expected);
  }
}
function finiteValues(x) {
  return tables.map(({m,t})=>{
    let state=t[x[0]];
    for(const e of x.slice(1)){
      const total=state.reduce(sum);
      state=t[e].map((v,c)=>v*(total-state[c])%m);
    }
    return state.reduce(sum)%m;
  });
}
function affineData(x) {
  const [, , next]=leadingTerms(x);
  const cube=normalizedJet(x).flat(), signed=signedJet(x.map(BigInt),roots[0]);
  return {cube,signed,affine:[BigInt(x.reduce(sum)),BigInt(next),...cube.slice(4),...signed.slice(2,4)]};
}
function leafForms(t,lattice,offset) {
  return [t.x.map((r,i)=>{
    const row=t.free[i]?lattice.basis[offset++].map(n=>BigInt(period)*n):zero(lattice.dimension+1);
    row[0]+=BigInt(r);
    return row;
  }),offset];
}
function invariants(t,x,parityFixed=false) {
  const out=[varianceDifference(x,zero(6)),coefficientsThrough(t.words,x,9)[9],
    ...signedJet(x,roots[0]).slice(4),...cubicQuadraticJet(x,t.x,t.free,4),
    ...cubicQuadraticJet(x,t.x,t.free,5)];
  if(parityFixed) out.push(...signedJet(x,roots[1]).slice(4));
  return out;
}
function transformed(form,lattice) {
  const result=zero(lattice.dimension+1);
  result[0]=form[0];
  for(let i=0;i<lattice.basis.length;i++)for(let j=0;j<result.length;j++)
    result[j]+=form[i+1]*lattice.basis[i][j];
  return result;
}
function iAffines(a,b,x,y) {
  const dim=x[0].length-1, base=zero(dim);
  const X=x.map(f=>f[0]), Y=y.map(f=>f[0]);
  const finite=(z,rec)=>fieldThirteen(z.map((r,i)=>rec.free[i]?Number(mod(r-1n,12n)+1n):Number(r)));
  const F=finite(X,a), G=finite(Y,b);
  if(F.some((x,i)=>x!==G[i]))return null;
  const S=signedJet(X,roots[1]), T=signedJet(Y,roots[1]);
  if(S[0]!==T[0]||S[1]!==T[1])return null;
  const delta=t=>{
    const s=signedJet(x.map(f=>evaluate(f,t)),roots[1]);
    const u=signedJet(y.map(f=>evaluate(f,t)),roots[1]);
    return [s[2]-u[2],s[3]-u[3]];
  };
  const constant=delta(base);
  const columns=base.map((_,j)=>delta(base.with(j,1n)).map((v,i)=>v-constant[i]));
  let rows=[];
  for(const [i,v] of constant.entries()){
    const eq=[v,...columns.map(c=>c[i])];
    if(substitute(rows,eq,1n).exponent.every(n=>n===0n))continue;
    rows=addEquation(rows,eq);
    if(!rows)return null;
  }
  const lattice=integerLattice(rows,dim);
  return lattice ? [x.map(r=>transformed(r,lattice)),y.map(r=>transformed(r,lattice))] : null;
}
function parityFingerprints(t) {
  if(t.fingerprint)return t.fingerprint;
  const ids=sites(t.x), found=new Set();
  for(let mask=0;mask<2**ids.length;mask++){
    const x=t.x.slice();
    ids.forEach((i,j)=>{if(mask>>j&1)x[i]+=period;});
    const residue=fieldThirteen(x).reduce((v,c)=>13*v+c,0);
    found.add(residue);
  }
  return t.fingerprint=found;
}
function compatibleParity(a,b) {
  const A=parityFingerprints(a), B=parityFingerprints(b);
  for(const key of A)if(B.has(key))return true;
  return false;
}
function everyParity(x,y,fn) {
  const dim=x[0].length-1;
  for(let mask=0;mask<2**dim;mask++){
    const map=rows=>rows.map(r=>[r.reduce((v,c,i)=>v+(i&&((mask>>(i-1))&1)?c:0n),r[0]),
      ...r.slice(1).map(c=>2n*c)]);
    fn(map(x),map(y));
  }
}
const stats={types:0,keys:0,compared:0,prelift:0,integer:0,identical:0,lifted:0,refined:0,parity0:0,
  parity1:0,parity2:0,parityRefined:0,parityOpen:0,checks:0};
const buckets=new Map();
for(const clipped of vectors(cutoff)){
  if(!canonical(clipped))continue;
  const [minimum,first]=leadingTerms(clipped);
  if(minimum!==7||select!==first)continue;
  const words=wordsThrough(clipped,9);
  assert(words.every(({word})=>word.every((c,i)=>c!==0||clipped[i]<cutoff)));
  const free=clipped.map(v=>v>=cutoff);
  for(const x of liftRepresentative(clipped)){
    if(totalResidue!==null&&x.reduce(sum)%period!==totalResidue)continue;
    const {affine,cube,signed}=affineData(x);
    const ninth=coefficientsThrough(words,x.map(BigInt),9)[9];
    const key=[first,...cube.slice(0,4),...signed.slice(0,2),...affine.map(x=>mod(x,6n)),
      mod(ninth,3n),mod(varianceDifference(x.map(BigInt),zero(6)),12n),...finiteValues(x)].join();
    const bucket=buckets.get(key)??[];
    bucket.push({x,free,words,affine});
    buckets.set(key,bucket);
    stats.types++;
  }
}
stats.keys=buckets.size;
console.log(JSON.stringify({types:stats.types,keys:stats.keys,
  pairs:[...buckets.values()].reduce((m,b)=>m+b.length*(b.length+1)/2,0)}));
const outcomes={}, parityOutcomes={}, leftover=[];
function cubicCancels(A,B,x,y) {
  const d=x[0].length-1;
  const get=(terms,rows)=>terms.filter(w=>w.weight===7).map(({word})=>
    Array.from({length:d},(_,i)=>word.reduce((v,c,j)=>v+(c===1?0n:rows[j][i+1]),0n)));
  const U=get(A,x), V=get(B,y);
  for(let i=0;i<d;i++)for(let j=i;j<d;j++)for(let k=j;k<d;k++){
    const at=rows=>rows.reduce((v,r)=>v+r[i]*r[j]*r[k],0n);
    if(at(U)!==at(V))return false;
  }
  return true;
}
function refine(a,b,x,y,parityFixed=false,extra=false) {
  let A,B,tenth=false;
  if(extra) {
    A=wordsThrough(a.x,10); B=wordsThrough(b.x,10);
    const stable=(words,t)=>words.every(({word})=>word.every((c,i)=>c!==0||!t.free[i]));
    tenth=stable(A,a)&&stable(B,b)&&cubicCancels(A,B,x,y);
  }
  const result=refineQuadraticChart(x,y,{lowerLeft:a.x,lowerRight:b.x,
    invariantDifference:(u,v)=>{
      const L=invariants(a,u,parityFixed),R=invariants(b,v,parityFixed);
      const current=L.map((c,i)=>c-R[i]);
      if(tenth)current.push(coefficientsThrough(A,u,10)[10]-coefficientsThrough(B,v,10)[10]);
      return current;
    },
    extraObstruction: parityFixed ? (x,y,p)=>Boolean(affinePairUnitLiftingPrime(
      a.x.map((v,i)=>a.free[i]?Number(mod(x[i][0]-1n,12n)+1n):v),x,y)||
      affinePairUnitLiftingPrime(a.x.map((v,i)=>a.free[i]?Number(mod(x[i][0]-1n,12n)+1n):v),x,y.toReversed())||
      extra&&chartLiftingObstruction(x,y,12,p)) : undefined,
  });
  const totals=parityFixed?parityOutcomes:outcomes;
  for(const [reason,n] of Object.entries(result.outcomes))totals[reason]=(totals[reason]??0)+n;
  return result;
}
for(const bucket of buckets.values()){
  for(const t of bucket)t.system=[t.affine,sites(t.x).map(i=>
    affineData(t.x.with(i,t.x[i]+period)).affine.map((v,k)=>v-t.affine[k]))];
  for(let i=0;i<bucket.length;i++)for(let j=i;j<bucket.length;j++){
    const a=bucket[i],b=bucket[j];
    stats.compared++;
    if(process.env.SIX_SPINE_PROGRESS&&stats.compared%30000===0)
      console.log(JSON.stringify({compared:stats.compared,leftover:leftover.length}));
    if(select===2&&i!==j&&!compatibleParity(a,b)){stats.prelift++;continue;}
    const [status,rows,count]=rationalSystem(a.system,b.system);
    if(status!=='survived')continue;
    const h=integerLattice(rows,count);
    if(!h)continue;
    stats.integer++;
    const [x,offset]=leafForms(a,h,0),[y]=leafForms(b,h,offset);
    if(equals(x,y)||equals(x,y.toReversed())){stats.identical++;continue;}
    if(affinePairUnitLiftingPrime(a.x,x,y)||affinePairUnitLiftingPrime(a.x,x,y.toReversed())){
      stats.lifted++;
      continue;
    }
    const first=refine(a,b,x,y);
    if(first.proved){stats.refined++;continue;}
    for(const item of first.remainders)everyParity(item.x,item.y,(X,Y)=>{
      stats.parity0++;
      const charts=iAffines(a,b,X,Y);
      if(!charts)return;
      stats.parity1++;
      const [x,y]=charts;
      if(equals(x,y)||equals(x,y.toReversed())){stats.parity2++;return;}
      const result=refine(a,b,x,y,true);
      if(result.proved)stats.parityRefined++;
      else {
        stats.parityOpen++;
        for(const item of result.remainders)leftover.push({a,b,...item});
      }
    });
  }
}
let strongerClosed=0;
const final=[];
for(const {a,b,x,y} of leftover){
  const result=refine(a,b,x,y,true,true);
  if(result.proved)strongerClosed++;
  else for(const next of result.remainders)final.push({a,b,...next});
}
let visited=0;
const stride=Math.max(1,Math.floor(stats.types/96));
for(const bucket of buckets.values())for(const t of bucket){
  if(visited++%stride!==0||stats.checks>=96)continue;
  const shifts=t.x.map((e,i)=>t.free[i]?(i+stats.checks)%3:0);
  const leaves=t.x.map((e,i)=>e+period*shifts[i]), polynomial=specialization(leaves.map(e=>e+1));
  const [minimum,first,next]=leadingTerms(leaves);
  assert.equal(minimum,7);
  assert.deepEqual(polynomial.slice(7,10),[BigInt(first),BigInt(next),coefficientsThrough(t.words,leaves.map(BigInt),9)[9]]);
  assert.deepEqual(finiteValues(t.x),tables.map(({m,q})=>Number(
    polynomial.reduceRight((s,c)=>(s*BigInt(q)+c)%BigInt(m),0n))));
  for(const [k,v] of affineData(leaves).affine.entries()){
    assert.equal(v,t.affine[k]+sites(t.x).reduce((s,i,j)=>s+BigInt(shifts[i])*t.system[1][j][k],0n));
  }
  checkCubic(leaves,polynomial);
  checkSigned(leaves,polynomial);
  stats.checks++;
}
console.log(JSON.stringify({stats,outcomes,parityOutcomes,strongerClosed,leftover:final.length}));
if(final.length)console.dir(final.slice(0,20).map(({a,b,dimension,x,y})=>[a.x,b.x,dimension,x,y]),{depth:6});
assert.equal(final.length,0,'Six-spine degree-seven comparison left unresolved lattices');
