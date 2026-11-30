import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';

function tenthNumerator(a,c,d,e) {
  const A = a+c+e;
  return 3n*A*A-3n*A*a+6n*A*d+69n*A+3n*a*a+3n*a*d-6n*a+3n*c+
    d**3n+9n*d*d+86n*d+231n;
}

let interpolationPoints=0;
for (let i=0;i<=3;i++) for (let j=0;j+i<=3;j++) {
  for (let k=0;k+j+i<=3;k++) for (let l=0;l+k+j+i<=3;l++) {
    const leaves=[5+i,2,8+j,14+k,5+l];
    const P=specialization(leaves.map(n=>n+1));
    const [a,,c,d,e]=leaves.map(BigInt);
    assert.equal(P[8],2n*(d+5n));
    assert.equal(3n*P[10],tenthNumerator(a,c,d,e));
    interpolationPoints++;
  }
}

const zero=[0n,0n], omega=[0n,1n], alpha=[1n,-1n];
const phases=[[1n,0n],[1n,1n],omega,[-1n,0n],[-1n,-1n],[0n,-1n]];
const add=([a,b],[c,d])=>[a+c,b+d];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c-b*d];
const scale=(n,[a,b])=>[n*a,n*b];
function pow(z,n) {
  let out=[1n,0n];
  for (let i=0;i<n;i++) out=mul(out,z);
  return out;
}

function jet(poly) {
  const out=Array(7).fill(zero);
  for (let i=poly.length-1;i>=0;i--) {
    for (let j=6;j>=1;j--) out[j]=add(mul(out[j],omega),mul(out[j-1],alpha));
    out[0]=add(mul(out[0],omega),[poly[i],0n]);
  }
  return out;
}

let sixthOrderChecks=0;
for (let r=5;r<=16;r++) {
  const a=r+12, e=r+48, c=8, d=14;
  const A=a+c+e, T=A+d+2;
  const x=jet(specialization([a,2,c,d,e].map(n=>n+1)));
  const y=jet(specialization([a+12,2,c,d,e-12].map(n=>n+1)));
  const delta=y.map((p,i)=>add(p,scale(-1n,x[i])));
  assert.deepEqual(delta.slice(0,6),Array(6).fill(zero));
  const D=12n*BigInt(2*a+12-A+d);
  const constant=mul(scale(3n,omega),mul(pow(scale(2n,alpha),2),phases[(d+a)%6]));
  const expected=mul(pow(alpha,T),scale(D,constant));
  assert.deepEqual(delta[6],expected);
  assert.notDeepEqual(expected,zero);
  sixthOrderChecks++;
}
assert.equal(interpolationPoints,35);
assert.equal(sixthOrderChecks,12);
console.log({interpolationPoints,sixthOrderChecks});
