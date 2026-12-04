import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import { cubicQuadraticSeries } from './cubic-quadratic-jet.mjs';

const zero=[0n,0n], one=[1n,0n], omega=[0n,1n], rho=[1n,1n], scale=[1n,-1n];
const add=([a,b],[c,d])=>[a+c,b+d];
const subtract=([a,b],[c,d])=>[a-c,b-d];
const multiply=([a,b],[c,d])=>[a*c-b*d,a*d+b*c-b*d];
const scalar=(n,[a,b])=>[n*a,n*b];
const norm=([a,b])=>a*a-a*b+b*b;
const mod3=n=>(n%3n+3n)%3n;
const powers=base=>[0,1,2,3,4,5].map(k=>Array(k).fill(base).reduce(multiply,one));
const rhoPowers=powers(rho), omegaPowers=powers(omega), scalePowers=powers(scale);

function sideWords(length) {
  if (length===0) return [[]];
  return [1,2].map(start=>Array.from({length},(_,i)=>i%2===0?start:3-start));
}

const choices=Array.from({length:6},(_,i)=>
  sideWords(i).flatMap(left=>sideWords(5-i).map(right=>{
    const word=[...left,0,...right];
    const weight=word.reduce((s,c)=>s+c,0);
    assert(weight===7||weight===8);
    return { word, k:weight-7 };
  })));

function correction(leaves) {
  let cubic=zero, adjusted=zero;
  for(const [i,e] of leaves.entries()) {
    if(e!==3&&e!==4)continue;
    for(const {word,k} of choices[i]) {
      const L=leaves.reduce((s,x,j)=>s+(word[j]===2?x:0),0);
      if(e===3) {
        cubic=add(cubic,scalar(2n,multiply(omegaPowers[(10+k)%6],rhoPowers[L%6])));
        if(k)adjusted=add(adjusted,scalar(2n,multiply(omega,rhoPowers[L%6])));
      } else adjusted=add(adjusted,multiply(omegaPowers[(8+k)%6],rhoPowers[(L+1)%6]));
    }
  }
  return [cubic,adjusted];
}

const constant=x=>[x,zero,zero,zero,zero];
const plus=(a,b)=>a.map((v,i)=>add(v,b[i]));
const product=(a,b)=>a.map((_,i)=>a.slice(0,i+1).reduce((s,v,j)=>add(s,multiply(v,b[i-j])),zero));
const q=constant(omega).with(1,scale), q2=product(q,q), q3=product(q2,q);
const G=plus(plus(constant(one),q2),q3);
function toJet(polynomial) {
  return polynomial.reduceRight((p,c)=>plus(product(p,q),constant([c,0n])),constant(zero));
}

const choose2=n=>n*(n-1n)/2n;
const fourLeafWeight=leaves=>leaves.reduce((s,e,i)=>s+BigInt(e===4?(i===0||i===5?1:2):0),0n);
const stats={normChecks:0,phaseChecks:0,fullChecks:0,evenCounts:0,uniqueEndpointChecks:0,degreeElevenChecks:0};
for(let code=0;code<8**6;code++) {
  const leaves=Array.from({length:6},(_,i)=>3+Math.floor(code/8**i)%8);
  const [cubic,adjusted]=correction(leaves);
  assert(norm(adjusted)<=400n);
  stats.normChecks++;
  if(leaves.every(e=>e%2===0)) {
    assert.equal(mod3(adjusted[0]+adjusted[1]),mod3(fourLeafWeight(leaves)));
    stats.evenCounts++;
  }
  if(leaves.every(e=>e>=4)&&fourLeafWeight(leaves)===1n) {
    const [a,b,c,d,e,f]=leaves;
    assert.equal(norm(adjusted)===0n,Math.abs(a+c+e-b-d-f)%6===3);
    stats.uniqueEndpointChecks++;
  }
  if(code%131!==0) continue;
  const x=leaves.map(BigInt);
  const all=cubicQuadraticSeries(x,leaves,leaves.map(e=>e>=5),4);
  const pure=cubicQuadraticSeries(x,Array(6).fill(5),Array(6).fill(true),4);
  assert.deepEqual(all.slice(0,3),pure.slice(0,3));
  const diff3=subtract(all[3],pure[3]), diff4=subtract(all[4],pure[4]);
  assert.deepEqual(diff3,multiply(scalePowers[3],cubic));
  assert.deepEqual(subtract(diff4,multiply(multiply(scale,[-6n,-8n]),diff3)),
    multiply(scalePowers[4],adjusted));
  stats.phaseChecks++;
  if(code%1310===0) {
    const poly=specialization(leaves.map(n=>n+1));
    const total=leaves.reduce((s,e)=>s+e,0);
    let denominator=constant(one);
    for(let i=0;i<total;i++) denominator=product(denominator,G);
    assert.deepEqual(product(denominator,all),toJet(poly));
    stats.fullChecks++;
    if(leaves.every(e=>e>=4)) {
      const [a,b,c,d,e,f]=x;
      const A=a+c+e, B=b+d+f, K=2n*(b+e)+c+d;
      assert.equal(poly[11],choose2(A)+choose2(B)+4n*(A+B)+2n*K+20n+fourLeafWeight(leaves));
      stats.degreeElevenChecks++;
    }
  }
}
console.log(stats);
