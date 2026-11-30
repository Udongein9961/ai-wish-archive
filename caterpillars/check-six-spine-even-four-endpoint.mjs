import assert from 'node:assert/strict';
import { add, multiplyByColors, specialization } from './coloring-polynomial.mjs';
import { roots, signedJet, varianceDistance } from './check-four-long-spine.mjs';
import { coefficientsThrough, wordsThrough } from './six-spine-coefficient-data.mjs';

const positiveWords=wordsThrough(Array(6).fill(7),13);
assert(positiveWords.every(({word})=>word.every(c=>c>0)));

function* simplex(dimension, degree, prefix=[]) {
  if(prefix.length===dimension){yield prefix;return;}
  for(let n=0n;n<=degree;n++) yield* simplex(dimension,degree-n,[...prefix,n]);
}

function leaves(A,B,K,h,z) {
  const c=(K+z)/2n-h, d=(K-z)/2n-h;
  const e=A-4n-c, b=h-e, f=B-b-d;
  return [4n,b,c,d,e,f];
}

function combination(A,B,K,h,z) {
  const x=leaves(A,B,K,h,z);
  const Q=4n*coefficientsThrough(positiveWords,x,13)[13];
  const W=varianceDistance(x,6);
  const D=signedJet(x,roots[0])[4];
  const Z=z*z-4n*h;
  return -792n*Q+17n*W-48n*D-(-792n*K+4452n)*Z;
}

let interpolation=0, fullChecks=0;
for(const [A0,B0,K0,h0,z0,h1,z1] of simplex(7,3n)) {
  const A=62n+4n*A0, B=62n+4n*B0, K=150n+4n*K0;
  const h=54n+4n*h0, z=6n+4n*z0, nextH=54n+4n*h1, nextZ=6n+4n*z1;
  const x=leaves(A,B,K,h,z);
  const [, , c,d,e,f]=x;
  assert(x.every(v=>v%2n===0n));
  const C=-594n*K+693n*(A+B)+2104n-495n*(A-B);
  assert.equal(C,198n*(-2n*c+3n*d-5n*e+6n*f)+2896n);
  assert.equal(combination(A,B,K,nextH,nextZ)-combination(A,B,K,h,z),
    8n*C*(nextH-h)-48n*(A-B)*(nextZ-z));
  interpolation++;
}

function positiveSpecialization(leaves) {
  let state;
  for(const e of leaves) {
    const previous=state;
    state=[1,2,3].map((c,i)=>{
      const start=previous ? previous.filter((_,j)=>j!==i).reduce(add) : [1n];
      const allowed=[0,1,2,3].filter(v=>v!==c);
      let end=multiplyByColors(start,[c]);
      for(let k=0;k<e;k++)end=multiplyByColors(end,allowed);
      return end;
    });
  }
  return state.reduce(add);
}

let tails=0;
function countTails(w) {
  if(w.length===5) {
    if(w.reduce((s,c)=>s+c,0)===9)tails++;
    return;
  }
  for(const c of [1,2,3])if(c!==w.at(-1))countTails([...w,c]);
}
countTails([]);

for(const [a,b,c,d,e] of simplex(5,2n)) {
  const x=[4,6+2*Number(b),6+2*Number(c),6+2*Number(d),6+2*Number(e),
    6+2*Number(a)];
  const polynomial=specialization(x.map(n=>n+1)), positive=positiveSpecialization(x);
  const A=BigInt(x[0]+x[2]+x[4]), B=BigInt(x[1]+x[3]+x[5]);
  const M6=x.reduce((s,n,i)=>s+BigInt(n===6?(i===0||i===5?1:2):0),0n);
  assert.equal(polynomial[11]-positive[11],1n);
  assert.equal(polynomial[12]-positive[12],A+3n);
  assert.equal(polynomial[13]-positive[13],A*(A-1n)/2n+2n*A+2n*B+8n+BigInt(tails)+M6);
  fullChecks++;
}
console.log({interpolation,fullChecks,tails});
