import assert from 'node:assert/strict';

const zero = [0n,0n], one = [1n,0n], omega = [0n,1n], alpha = [1n,-1n];
const phases = [one,[1n,1n],omega,[-1n,0n],[-1n,-1n],[0n,-1n]];
const add = ([a,b],[c,d]) => [a+c,b+d];
const multiply = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c-b*d];
const scale = (n,[a,b]) => [n*a,n*b];
const constant = value => [value,zero,zero,zero,zero];
const plus = (a,b) => a.map((p,i) => add(p,b[i]));
const times = (a,b) => a.map((_,i) => a.slice(0,i+1).reduce((sum,p,j) => add(sum,multiply(p,b[i-j])),zero));
const q = [omega,alpha,zero,zero,zero];
const qPowers = [constant(one)];
for (let i=1;i<=27;i++) qPowers.push(times(qPowers.at(-1),q));
const G = plus(constant(one),plus(qPowers[2],qPowers[3]));
const F = plus(constant(one),plus(qPowers[1],qPowers[2]));
const H = plus(constant(one),plus(qPowers[1],qPowers[3]));
function divideByAlpha(v) {
  return multiply(v,[2n,1n]).map(n => {
    assert.equal(n%3n,0n);
    return n/3n;
  });
}
const g = G.map(divideByAlpha);
assert.deepEqual(g[0],one);
const inverse = constant(one);
for (let i=1;i<=4;i++) for (let j=1;j<=i;j++) inverse[i] = add(inverse[i],scale(-1n,multiply(g[j],inverse[i-j])));
const U = times(F.map(divideByAlpha),inverse);
const R = times(H.map(divideByAlpha),inverse).map(v => multiply(phases[5],v));
assert.deepEqual(R.slice(0,2),[one,zero]);
const UPower = [constant(one)];
for (let i=1;i<=4;i++) UPower.push(times(UPower.at(-1),U));
const RSecondSquared = multiply(R[2],R[2]);
const prefactors = new Map();
for (let s=0;s<=27;s++) for (let m=0;m<=4;m++) {
  const prefactor = times(qPowers[s],UPower[m]);
  const linear = add(add(multiply(prefactor[2],R[2]),multiply(prefactor[1],R[3])),multiply(prefactor[0],R[4]));
  const quadratic = multiply(prefactor[0],RSecondSquared);
  prefactors.set(s+','+m,[prefactor[4],linear,quadratic]);
}

const words = [[0],[1],[2],[3]];
for (let length=1;length<5;length++) {
  const previous = words.splice(0);
  for (const word of previous) for (let color=0;color<4;color++) if (color!==word.at(-1)) words.push([...word,color]);
}

// On any type where exponents vary by multiples of six, and values below five are fixed.
export function fourthCubicTerms(representative) {
  return words.flatMap(word => {
    let s = 0, m = 0, loadAtRepresentative = 0;
    const twos = [];
    for (const [i,color] of word.entries()) {
      s+=color;
      if (color===0 || color===3) m+=representative[i];
      if (color===0) s+=representative[i];
      if (color===2) {
        loadAtRepresentative+=representative[i];
        twos.push(i);
      }
    }
    if (m>4) return [];
    const phase = phases[loadAtRepresentative%6];
    return [{twos,coefficients:prefactors.get(s+','+m).map(v => multiply(phase,v))}];
  });
}

export function fourthCubicValue(terms,leaves) {
  let total = zero;
  for (const {twos,coefficients:[c,l,h]} of terms) {
    const n = twos.reduce((sum,i) => sum+leaves[i],0n);
    total = add(total,add(c,add(scale(n,l),scale(n*(n-1n)/2n,h))));
  }
  return total;
}

export function verifyFourthCubic(representative,polynomial) {
  const T = representative.reduce((sum,n) => sum+n,0);
  let invAlphaPower = one;
  for (let i=0;i<T;i++) invAlphaPower = multiply(invAlphaPower,[2n,1n]);
  let inverseGPower = constant(one);
  for (let i=0;i<T;i++) inverseGPower = times(inverseGPower,inverse);
  const translated = polynomial.reduceRight((state,c) => plus(times(state,q),constant([c,0n])),constant(zero));
  const predicted = multiply(times(translated,inverseGPower)[4],invAlphaPower).map(n => {
    const denominator = 3n**BigInt(T);
    assert.equal(n%denominator,0n);
    return n/denominator;
  });
  assert.deepEqual(fourthCubicValue(fourthCubicTerms(representative),representative.map(BigInt)),predicted);
}
