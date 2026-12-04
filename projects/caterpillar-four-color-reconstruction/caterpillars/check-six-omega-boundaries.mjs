import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import { leadingExceptionalWeight, omegaBoundaryJet } from './six-spine-omega-boundaries.mjs';

const size=12,zero=[0n,0n],one=[1n,0n];
const constant=c=>[c,...Array(size-1).fill(zero)];
const q=[[0n,1n],[1n,-1n],...Array(size-2).fill(zero)];
const multiply=([a,b],[c,d])=>[a*c-b*d,a*d+b*c-b*d];
const plus=([a,b],[c,d])=>[a+c,b+d];
function product(a,b) {
  const out=constant(zero);
  for(const [i,p] of a.entries()) for(const [j,r] of b.entries()) {
    if(i+j<size)out[i+j]=plus(out[i+j],multiply(p,r));
  }
  return out;
}
function power(base,n) {
  let out=constant(one);
  while(n>0){
    if(n%2===1)out=product(out,base);
    n>>=1;
    base=product(base,base);
  }
  return out;
}
const q2=product(q,q),q3=product(q2,q),G=q2.map((v,i)=>plus(plus(v,q3[i]),i===0?one:zero));
let comparisons=0, splittingChecks=0, fifthSplittingChecks=0, sixthSplittingChecks=0;
const known=[[3,3,3,3,3,3],[3,3,4,4,5,5],[7,6,5,4,3,13],[8,8,8,9,11,12]];
const cases=known.concat(Array.from({length:60},(_,j)=>Array.from({length:6},(_,i)=>
  3+(j*j+7*i*j+i*i+11*i+3*j)%15)));
for(const e of cases){
  const full=specialization(e.map(n=>n+1));
  const direct=full.reduceRight((carry,n)=>{
    const out=product(carry,q);
    out[0]=plus(out[0],[n,0n]);
    return out;
  },constant(zero));
  const denominator=power(G,e.reduce((a,b)=>a+b));
  for(const order of [6,7,8,9,10,11]){
    const free=e.map(n=>n>order);
    const representatives=e.map(n=>n<=order?n:order+1+(n-order-1)%6);
    const partial=omegaBoundaryJet(representatives,free,e.map(BigInt),order);
    assert.deepEqual(product(partial,denominator).slice(0,order+1),direct.slice(0,order+1));
    comparisons++;
    if(order===6&&e.every(n=>n>=4)) {
      const exceptional=omegaBoundaryJet(representatives,free,e.map(BigInt),order,false);
      assert.deepEqual(exceptional[4],multiply([9n,9n],leadingExceptionalWeight(e,4)));
      splittingChecks++;
      if(e.every(n=>n>=5)) {
        assert.deepEqual(exceptional[5],multiply([18n,9n],leadingExceptionalWeight(e,5)));
        const [a,b,c,d,leafE,f]=e.map(BigInt);
        const A=a+c+leafE,B=b+d+f,h=b+leafE,z=c-d,K=2n*h+c+d;
        const choose2=n=>n*(n-1n)/2n, choose3=n=>n*(n-1n)*(n-2n)/6n;
        const pure=2n*(choose3(A)+choose3(B)+2n*A*B+21n*(A+B)+3n*(choose2(A)+choose2(B))+32n)+
          K*K-2n*K+z*z-4n*h;
        const fifth=e.reduce((s,n,i)=>s+(n===5?(i===0||i===5?1n:2n):0n),0n);
        assert.equal(2n*full[12],pure+2n*fifth);
        fifthSplittingChecks++;
        if(e.every(n=>n>=6)) {
          assert.deepEqual(exceptional[6],multiply([-54n,0n],leadingExceptionalWeight(e,6)));
          sixthSplittingChecks++;
        }
      }
    }
  }
}
assert.equal(comparisons,384);
console.log({fullPolynomials:cases.length,comparisons,splittingChecks,fifthSplittingChecks,sixthSplittingChecks});
