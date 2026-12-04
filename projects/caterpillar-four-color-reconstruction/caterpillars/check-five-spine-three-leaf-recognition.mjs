import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';

const omega = [0n,1n], alpha = [1n,-1n], zero = [0n,0n], one = [1n,0n];
const add = ([a,b],[c,d]) => [a+c,b+d];
const multiply = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c-b*d];
const scale = (n,[a,b]) => [n*a,n*b];
const phases = [[1n,0n],[1n,1n],[0n,1n],[-1n,0n],[-1n,-1n],[0n,-1n]];
const phase = n => phases[(n%6+6)%6];
const constant = z => [z,zero,zero,zero];
const jetAdd = (a,b) => a.map((p,i) => add(p,b[i]));
function jetMultiply(a,b) {
  return a.map((_,i) => a.slice(0,i+1).reduce((sum,p,j) => add(sum,multiply(p,b[i-j])),zero));
}
function jetPower(a,n) {
  let result = constant(one);
  for (let j=0;j<n;j++) result = jetMultiply(result,a);
  return result;
}
const q = [omega,alpha,zero,zero];
const G = jetAdd(constant(one),jetAdd(jetPower(q,2),jetPower(q,3)));
const taylor = polynomial => polynomial.reduceRight((jet,p) =>
  jetAdd(jetMultiply(jet,q),constant([p,0n])),constant(zero));

let eighthChecks = 0, ninthChecks = 0, phaseChecks = 0;
for (let mask=0;mask<8;mask++) {
  for (let n=0;n<24;n++) {
    const a = mask&1 ? 2 : 3+n%9;
    const c = mask&2 ? 2 : 3+(5*n+1)%11;
    const e = mask&4 ? 2 : 3+(7*n+2)%10;
    const b = 3+n%5, d = 3+(5*n+Math.floor(n/3))%9;
    const A = a+c+e, B = b+d, T = A+B;
    const h3 = Number(b===3)+Number(d===3), h4 = Number(b===4)+Number(d===4);
    const E3 = Number(a===3)+Number(e===3), C3 = Number(c===3);
    const leaves = [a,b,c,d,e];
    const polynomial = specialization(leaves.map(x => x+1));
    const extra = [0,2,4,8,2,5,8,14][mask];
    assert.deepEqual(polynomial.slice(7,9),[1n,BigInt(B+3+h3+extra)]);
    eighthChecks++;
    const positiveNine = B*(B-1)/2+2*T+13;
    if (mask===0) {
      assert.equal(polynomial[9],BigInt(positiveNine+(B+3)*h3+h4+2*E3+4*C3+Number(h3===2)));
      ninthChecks++;
    }
    if (mask===2 && h3===2) {
      assert.equal(polynomial[9],BigInt(positiveNine+2*T+31+4*E3));
      ninthChecks++;
    }
  }
}

for (let B=6;B<=11;B++) for (let c=11;c<=16;c++) {
  const low = [2,3,c,B-3,2], A = c+4;
  const bHigh = B===6 ? 3 : 4;
  const high = [3,bHigh,c-8,B+6-bHigh,3];
  const p = taylor(specialization(low.map(x => x+1)));
  const qJet = taylor(specialization(high.map(x => x+1)));
  const diff = qJet.map((value,i) => add(value,scale(-1n,p[i])));
  const phaseDifference = add(multiply([1n,-2n],phase(B)),scale(-1n,multiply([1n,3n],phase(A))));
  const factor = multiply(jetPower(G,A+B)[0],scale(6n,omega));
  assert.deepEqual(diff.slice(0,2),[zero,zero]);
  assert.deepEqual(diff[2],multiply(factor,phaseDifference));
  assert.notDeepEqual(diff[2],zero);
  phaseChecks++;
}
for (const r of phases) assert.notDeepEqual(multiply([1n,-2n],r),[1n,3n]);
console.log({eighthChecks,ninthChecks,phaseChecks,relativePhases:6});
