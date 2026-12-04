import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import { coefficientsThrough, wordsThrough } from './six-spine-coefficient-data.mjs';

const sum = xs => xs.reduce((a, b) => a+b, 0);
const sorted = xs => xs.toSorted((a, b) => a-b);
const zero = [0n, 0n], one = [1n, 0n];
const add = ([a, b], [c, d]) => [a+c, b+d];
const times = ([a, b], [c, d]) => [a*c-b*d, a*d+b*c-b*d];
const choose2 = n => n*(n-1n)/2n;
const choose3 = n => n*(n-1n)*(n-2n)/6n;
const residue = n => (n%6+6)%6;

function sideData(x, i) {
  const [a,b,c,d,e,f] = x;
  if (i === 0) return [[0], c+e, b+d+f];
  if (i === 1) return [[d+f,c+e], 0, a];
  if (i === 2) return [[a,b], e, d+f];
  return sideData(x.toReversed(), 5-i);
}

function checkLow(x, i, alpha, beta) {
  const T = BigInt(sum(x)), m = BigInt(x[i]), n = BigInt(alpha.length);
  const words = wordsThrough(x, 13).filter(({word}) =>
    word[i] === 3 && word.every((c, j) => j === i || c === 1 || c === 2));
  const exponents = degree => sorted(words.filter(w => w.weight === degree).map(({word}) =>
    x[i]+sum(x.filter((_, j) => word[j] === 2))));
  assert.deepEqual(exponents(10), sorted(alpha));
  assert.deepEqual(exponents(11), sorted(beta));
  assert.deepEqual(sorted(alpha.map(a => Number(T+m)-a)), sorted(beta));
  const [h0,h1,j12,j13] = coefficientsThrough(words, x.map(BigInt), 13).slice(10);
  const a = alpha.map(BigInt), b = beta.map(BigInt);
  const S = a.reduce((s,e)=>s+e,0n);
  const P2 = a.reduce((s,e)=>s+e*e,0n);
  const h2 = j12-T*h0, h3 = j13-T*(h0+h1);
  assert.equal(h0,n);
  assert.equal(h1,S+n);
  assert.equal(2n*h2,P2-5n*S+2n*n*T+4n*n*m);
  const powers3 = a.reduce((s,e)=>s+choose3(e)-e*(e-1n)-e,0n);
  const powers2 = b.reduce((s,e)=>s+choose2(e)-e,0n);
  assert.equal(h3,powers3+powers2+m*(S-n));
  if(n===2n) {
    const squareExpression = (S-4n)*P2+4n*m*m+4n*(2n*T-5n)*m
      +4n*(T*T-T*S-3n*T)+S*(22n-S*S)/3n;
    assert.equal(4n*h3,squareExpression);
  }
}

function rootJetCheck(x, i, alpha, beta, delay, usePolynomial) {
  const m=x[i], limit=m+delay+4;
  const constant = a => [a,...Array(limit).fill(zero)];
  const q=constant([0n,1n]).with(1,one);
  const plus = (a,b) => a.map((v,j)=>add(v,b[j]));
  const minus = (a,b) => a.map((v,j)=>add(v,b[j].map(c=>-c)));
  function product(a,b) {
    const out=constant(zero);
    for(let j=0;j<=limit;j++) for(let k=0;k<=limit-j;k++)
      if (a[j].some(Boolean)&&b[k].some(Boolean)) out[j+k]=add(out[j+k],times(a[j],b[k]));
    return out;
  }
  function power(a,n) {
    let out=constant(one);
    while(n>0) {
      if(n%2) out=product(out,a);
      a=product(a,a);
      n=Math.floor(n/2);
    }
    return out;
  }
  const colors=[constant(one),q,power(q,2),power(q,3)];
  const leaf=colors.map((_,c)=>colors.filter((_,k)=>k!==c).reduce(plus));
  const [F,G,V]=[leaf[3],leaf[1],leaf[2]];
  let state;
  for(const e of x) {
    const previous=state;
    state=colors.map((p,c)=>{
      const local=product(p,power(leaf[c],e));
      const prior=previous?.filter((_,k)=>k!==c).reduce(plus);
      return prior ? product(local,prior) : local;
    });
  }
  const whole=state.reduce(plus);
  if(usePolynomial) {
    const actual=specialization(x.map(n=>n+1));
    const direct=actual.reduceRight((p,c)=>plus(product(p,q),constant([c,0n])),constant(zero));
    assert.deepEqual(whole,direct);
  }
  const A=x[0]+x[2]+x[4], B=x[1]+x[3]+x[5], T=A+B;
  const pure=product(power(q,9),plus(product(power(G,A),power(V,B)),product(power(G,B),power(V,A))));
  const residual=minus(whole,pure);
  assert.equal(residual.findIndex(coeff=>coeff.some(Boolean)),m+delay);
  const group=e=>product(power(G,T-e),power(V,e-m));
  const split=plus(alpha.map(group).reduce(plus),product(q,beta.map(group).reduce(plus)));
  const isolated=product(product(power(q,10),plus(constant(one),power(q,m-3))),
    product(power(F,m),split));
  assert.deepEqual(residual,isolated);
}

let lowChecks=0, jetChecks=0, fullChecks=0;
const delays=new Set();
for(const gap of [10,400]) for(let i=0;i<6;i++) for(let r=0;r<12;r++) {
  const m=10+r%3;
  const x=Array.from({length:6},(_,j)=>i===j?m:m+gap+(j*17+r*(j*j+1))%31);
  const [even,w,z]=sideData(x,i);
  const alpha=even.map(s=>s+m+w), beta=even.map(s=>s+m+z);
  checkLow(x,i,alpha,beta);
  lowChecks++;
  const delay=2*Number(even.length===2&&residue(even[0]-even[1])===3)+Number(residue(w-z)===5);
  if(r<2||!delays.has(delay)) {
    const full=gap===10&&r===0;
    rootJetCheck(x,i,alpha,beta,delay,full);
    if(full) fullChecks++;
    delays.add(delay);
    jetChecks++;
  }
}
assert.deepEqual([...delays].toSorted(),[0,1,2,3]);
console.log({lowChecks,jetChecks,fullChecks,delays:[...delays].toSorted()});
