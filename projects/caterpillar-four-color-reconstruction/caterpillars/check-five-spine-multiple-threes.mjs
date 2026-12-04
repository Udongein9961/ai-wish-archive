import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import { varianceDifference } from './check-four-long-spine.mjs';

const indicator = (x,y) => BigInt(x===y);
const choose = (n,k) => {
  let value = 1n;
  for (let j=0n;j<k;j++) value=value*(n-j)/(j+1n);
  return value;
};
const polynomial = leaves => specialization(leaves.map(n => n+1));
const variance = (left,right) => varianceDifference(left.map(BigInt),right.map(BigInt));

function* words(values,remaining,word=[]) {
  if (remaining===0) {
    yield word;
    return;
  }
  for (const value of values) yield* words(values,remaining-1,[...word,value]);
}

let lowChecks=0, varianceChecks=0;
const knownElevenths = new Map(), knownVariances = new Map();
function checkGrid(leaves) {
  const [a,b,c,d,e] = leaves.map(BigInt), A=a+c+e, B=b+d, T=A+B;
  const x=a-e, y=b-d;
  const h = n => indicator(b,n)+indicator(d,n);
  const E = n => indicator(a,n)+indicator(e,n);
  const C = n => indicator(c,n);
  const p = polynomial(leaves);
  const positiveNine = choose(B,2n)+2n*A+2n*B+13n;
  const positiveTen = choose(B,3n)+2n*choose(B,2n)+choose(A,2n)+A*B+10n*A+11n*B+c+14n;
  const crossEnds = indicator(a,3n)*indicator(d,3n)+indicator(b,3n)*indicator(e,3n);
  assert.equal(p[8],B+3n+h(3n));
  assert.equal(p[9],positiveNine+(B+3n)*h(3n)+h(4n)+2n*E(3n)+4n*C(3n)+indicator(h(3n),2n));
  assert.equal(p[10],positiveTen+h(3n)*(choose(B,2n)+2n*T+15n)+(T+9n)*E(3n)+
    (2n*T+14n)*C(3n)+(B+3n)*h(4n)+h(5n)+2n*E(4n)+4n*C(4n)+
    9n*indicator(h(3n),2n)+indicator(h(3n),1n)*h(4n)+2n*(C(3n)*E(3n)+crossEnds)+indicator(E(3n),2n));
  const v = 104n*(c-3n)**2n-(64n*(A-9n)+24n*(B-6n))*(c-3n)+40n*x*x+36n*y*y-24n*x*y;
  const sumKey = `${A},${B}`;
  const adjustedVariance=variance(leaves,[3,3,3,3,3])-v;
  if (knownVariances.has(sumKey)) {
    assert.equal(knownVariances.get(sumKey),adjustedVariance);
    varianceChecks++;
  } else knownVariances.set(sumKey,adjustedVariance);
  lowChecks++;

  let key, remainder;
  if (h(3n)===2n && E(3n)+C(3n)===0n) {
    const term=4n*c*c+c+3n*x*x+2n*((T+12n)*E(4n)+(2n*T+16n)*C(4n)+2n*E(5n)+4n*C(5n));
    key=`both-even,${A}`;
    remainder=2n*p[11]-term;
  } else if (a===3n && c===3n && e>3n && h(3n)===0n && h(4n)===0n) {
    const term=2n*y*y-4n*x*y-6n*y+(x-y)**2n+4n*h(6n);
    key=`odd,${A},${B},${h(5n)}`;
    remainder=4n*p[11]-term;
  } else if (b===3n && c===3n && d>3n && a>=5n && e>=5n) {
    const term=5n*x*x-4n*x*y+2n*(B-c-5n)*x+(x-y)**2n+8n*E(5n);
    key=`mixed,${A},${B}`;
    remainder=4n*p[11]-term;
  } else return;
  if (knownElevenths.has(key)) assert.equal(remainder,knownElevenths.get(key));
  else knownElevenths.set(key,remainder);
}

for (const leaves of words([3,4,5,6,7,8],5)) {
  if (leaves.filter(e => e===3).length>=2) checkGrid(leaves);
}
for (const leaves of [[4,3,8,3,9],[5,3,10,3,6],[3,3,4,3,17],[3,3,8,3,13],
  [4,3,14,3,21],[5,3,16,3,18],[3,12,3,14,9],[3,14,3,12,9]]) checkGrid(leaves);

let oppositeChecks=0;
for (let u=2;u<=12;u++) for (let c=7;c<=14;c++) for (let d=4;d<=11;d++) {
  const y=3-d;
  const X=[3,3,c,d,u+3], Y=[u+5,3,c-2,d,3];
  const p=polynomial(X), q=polynomial(Y);
  assert.equal(p[10],q[10]);
  assert.equal(variance(Y,X),BigInt(-288*c+288*u+1440-48*y*(u+2)));
  const diff=-(u+7)*c+7*u+26-3*(u+1)*y+4*Number(c===7)-2*Number(u===2)-2*Number(y===-1);
  assert.equal(q[11]-p[11],BigInt(diff));
  oppositeChecks++;
}

let boundedChecks=0;
for (let u=2;u<=9;u++) for (const center of [0,1]) for (const end of [0,1]) {
  const den=u*u-9*u-4;
  const num=6*(u*u+5*u+9)-24*center+12*Number(u===2)+12*end;
  if (num%den===0) {
    const y=num/den, c6=6*u+30-y*(u+2);
    assert(y>=0 || c6%6!==0 || c6<42 || Number(c6===42)!==center || Number(y===-1)!==end);
  }
  boundedChecks++;
}

let fourLeafChecks=0;
for (let d=4;d<=20;d++) {
  const X=[3,3,4,d,6], Y=[3,3,6,d,4];
  const p=polynomial(X),q=polynomial(Y);
  assert.equal(p[10],q[10]);
  assert.equal(variance(Y,X),0n);
  assert.equal(q[11]-p[11],BigInt(d+2));
  fourLeafChecks++;
}

const fixedCases = [
  [[3,3,4,6,7],[5,3,6,6,3],11,4428n,4427n],
  [[3,3,4,7,8],[6,3,6,7,3],11,5390n,5393n],
  [[3,3,4,8,11],[9,3,6,8,3],11,7391n,7414n],
  [[3,3,4,3,6],[3,3,6,3,4],11,3294n,3305n],
  [[4,3,8,3,9],[5,3,10,3,6],12],
];
for (const [X,Y,degree,first,second] of fixedCases) {
  const p=polynomial(X),q=polynomial(Y);
  assert.equal(variance(Y,X),0n);
  assert.deepEqual(p.slice(0,degree),q.slice(0,degree));
  assert.notEqual(p[degree],q[degree]);
  if (first!==undefined) assert.deepEqual([p[degree],q[degree]],[first,second]);
}

console.log({ lowChecks,varianceChecks,eleventhProfiles:knownElevenths.size,oppositeChecks,
  boundedChecks,fourLeafChecks,fixedCases:fixedCases.length });
