import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import { varianceDifference } from './check-four-long-spine.mjs';

const fixedProfiles = new Map();
let checkedCoefficients = 0;
let repeatedProfiles = 0;
for (const site of [0, 1, 2]) {
  for (let index=0; index<6**4; index++) {
    let remaining = index;
    const leaves = Array.from({length:5}, (_,i) => {
      if (i===site) return 3;
      const leaf = 4+remaining%6;
      remaining = Math.floor(remaining/6);
      return leaf;
    });
    const [a,b,c,d,e] = leaves.map(BigInt);
    if (site===0 && (b<6n || d<6n)) continue;
    if (site===1 && (a<5n || e<5n)) continue;
    const A = a+c+e, B = b+d, x = a-e, y = b-d;
    const h = k => BigInt(b===k)+BigInt(d===k);
    const E = k => BigInt(a===k)+BigInt(e===k);
    let variable;
    if (site===0) variable = 2n*y*y-4n*x*y-4n*y+4n*h(6n);
    else if (site===1) variable = 5n*x*x-4n*x*y+2n*(B-c-5n)*x+8n*E(5n);
    else variable = 5n*x*x+3n*y*y-6n*x*y+4n*h(6n)+8n*E(5n);
    const polynomial = specialization(leaves.map(n => n+1));
    const key = [site,A,B,c,h(4n),h(5n),E(4n)].join(',');
    const constant = 4n*polynomial[11]-variable;
    if (fixedProfiles.has(key)) {
      assert.equal(constant,fixedProfiles.get(key),String(leaves));
      repeatedProfiles++;
    } else {
      fixedProfiles.set(key,constant);
    }
    checkedCoefficients++;
  }
}

const zero = [0n, 0n], omega = [0n, 1n], alpha = [1n, -1n];
const add = ([a,b],[c,d]) => [a+c,b+d];
const times = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c-b*d];
function cubicJet(polynomial, degree) {
  const out = Array.from({length:degree+1}, () => zero);
  for (let i=polynomial.length-1; i>=0; i--) {
    for (let j=degree; j>=1; j--) out[j] = add(times(out[j],omega),times(out[j-1],alpha));
    out[0] = add(times(out[0],omega),[polynomial[i],0n]);
  }
  return out;
}

function compare(left, right, separatingOrder) {
  const p = specialization(left.map(n => n+1)), q = specialization(right.map(n => n+1));
  assert.deepEqual(p.slice(0,12),q.slice(0,12));
  assert.equal(varianceDifference(left.map(BigInt),right.map(BigInt)),0n);
  const difference = p.map((coefficient,i) => (q[i] ?? 0n)-coefficient);
  for (let i=p.length; i<q.length; i++) difference.push(q[i]);
  const jets = cubicJet(difference,separatingOrder);
  assert.deepEqual(jets.slice(0,separatingOrder),Array.from({length:separatingOrder}, () => zero));
  assert.notDeepEqual(jets[separatingOrder],zero);
}

for (const n of [1,4,7]) {
  // An endpoint with six leaves has zero contribution through the seventh order.
  compare([12,3,1+15*n,3+10*n,6+3*n],[6,3,1+15*n,3+10*n,12+3*n],7);
}
for (const n of [2,5,8]) {
  // A five-leaf endpoint can change the fifth-order term, and gives no cancellation.
  compare([5,3,15*n-1,3+10*n,6+3*n],[6,3,15*n-1,3+10*n,5+3*n],5);
}
compare([5,3,15,13,10],[7,3,15,13,8],3);

console.log({
  checkedCoefficients,
  repeatedProfiles,
  fixedProfiles: fixedProfiles.size,
  unitRootSeparations: 7
});
