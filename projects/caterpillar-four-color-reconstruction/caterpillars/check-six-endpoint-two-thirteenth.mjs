import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';

const leaves=(A,B,K,b,c)=>[2n,b,c,c-2n*b+K,A-2n-c,B-b-(c-2n*b+K)];
function twiceVariable(A,K,b,c) {
  return 4n*A*b*b-4n*A*K*b-2n*A*b-4n*A*c-2n*K*K*b+2n*K*b*b-10n*K*b+
    12n*K*c+11n*b*b-22n*b*c-7n*b+12n*c*c+12n*c;
}
function* simplex(dimension,degree,prefix=[]) {
  if(dimension===0) {yield prefix;return;}
  for(let r=0;r<=degree;r++) yield* simplex(dimension-1,degree-r,[...prefix,BigInt(r)]);
}
function thirteenth(e) {
  assert(e.slice(1).every(n=>n>=7n));
  return specialization(e.map(n=>Number(n+1n)))[13];
}
let checks=0;
for(const [a,s,k,u,v] of simplex(5,3)) {
  const [A,B,K,b,c]=[44n+a,70n+s,40n+k,12n+u,14n+v];
  assert.equal(2n*(thirteenth(leaves(A,B,K,b,c))-thirteenth(leaves(A,B,K,12n,14n))),
    twiceVariable(A,K,b,c)-twiceVariable(A,K,12n,14n));
  checks++;
}
assert.equal(checks,56);
console.log({checks,fullPolynomials:2*checks});
