import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import { varianceDifference } from './check-four-long-spine.mjs';

const residue = (x, n) => ((x % n) + n) % n;
const indicator = (x, y) => Number(x === y);
const phase = [[1, 0], [1, 1], [0, 1], [-1, 0], [-1, -1], [0, -1]];
const rootPower = n => phase[residue(n, 6)];
const alpha = [1, -1];
const add = ([a,b], [c,d]) => [a+c, b+d];
const scale = (n, [a,b]) => [n*a, n*b];
const multiply = ([a,b], [c,d]) => [a*c-b*d, a*d+b*c-b*d];
const isZero = a => a.every(u => u === 0);

function phaseSum(leaves, tags, level, weighted = false) {
  const [a,b,c,d,e] = leaves;
  const A = a+c+e, B = b+d;
  let sum = [0,0];
  function include(terms) {
    for (const [q, exponent] of terms) {
      sum = add(sum, scale(weighted ? exponent : 1, rootPower(2*q+exponent)));
    }
  }
  if (tags[1] === level)
    include([[-1,B-level],[0,a+d],[0,A-a],[1,A]]);
  if (tags[3] === level)
    include([[-1,B-level],[0,e+b],[0,A-e],[1,A]]);
  if (tags[2] === level)
    include([[0,B],[0,A-level],[0,a+d],[0,b+e]]);
  if (tags[4] === level)
    include([[0,B],[0,A-level]]);
  return sum;
}

function comparison(X, Y, tagsX = X, tagsY = Y) {
  const [,b,c,d,e] = X, [,bp,cp,dp,ep] = Y;
  const A = c+e+3, B = b+d, T = A+B;
  const k = cp-c, x = 3-e, y = b-d, yp = bp-dp, square = yp*yp-y*y;
  const evenCount = (tags, n) => indicator(tags[1],n)+indicator(tags[3],n);
  const g = evenCount(tagsX,5)-evenCount(tagsY,5);
  const h6Change = evenCount(tagsY,6)-evenCount(tagsX,6);
  const eps = indicator(tagsY[4],4);
  const V = 2*k*(6*k+12+6*x-B)+3*square-2*((x+k)*yp-x*y);
  const J = k*(5*k+31+4*x)+square+2*(x+1)*y-2*(x+k+1)*yp-4*T-36+
    (2*T+22)*eps-2*(B+3)*g+2*h6Change+
    4*(indicator(tagsY[4],5)-indicator(tagsX[4],5))+8*indicator(k,1)+
    4*(indicator(tagsY[3],4)-indicator(tagsX[3],4));
  const delta = (n, weighted = false) =>
    add(phaseSum(Y,tagsY,n,weighted),scale(-1,phaseSum(X,tagsX,n,weighted)));
  const D5 = scale(-g,add(rootPower(A),scale(-1,rootPower(B-3))));
  const C6 = add(scale(2,delta(4,true)),multiply(alpha,add(D5,scale(-2,delta(6)))));
  return { V, J, C4: delta(4), C5: delta(5), C6, delta };
}

const modulus = 24;
const allResidues = Array.from({ length: modulus }, (_, i) => i);
const evens = [5,6,7];
const ends = [4,5,6,7];
const options = tag => tag === 7 ? allResidues : [tag];
let residueChecks = 0;
const cells = {};
for (const epTag of ends) for (const bTag of evens) for (const dTag of evens)
  for (const bpTag of evens) for (const dpTag of evens) {
    const h5 = indicator(bTag,5)+indicator(dTag,5);
    const h5p = indicator(bpTag,5)+indicator(dpTag,5);
    if (h5 > 1 || h5p > 1) continue;
    const k = 4+h5-h5p-2*indicator(epTag,4);
    const eTag = Math.min(7,epTag+k);
    const tagsX = [3,bTag,4,dTag,eTag], tagsY = [3,bpTag,4+k,dpTag,epTag];
    for (const ep of options(epTag)) for (const b of options(bTag))
      for (const d of options(dTag)) for (const bp of options(bpTag)) {
        const dp = residue(b+d-bp,modulus);
        if (dpTag !== 7 && dp !== dpTag) continue;
        const X = [3,b,4,d,ep+k], Y = [3,bp,4+k,dp,ep];
        const { V, J, C4, C5, C6 } = comparison(X,Y,tagsX,tagsY);
        residueChecks++;
        if (V % modulus || J % modulus || !isZero(C4) || !isZero(C5) ||
            C6.some(value => value % modulus)) continue;
        const key = [epTag,bTag,dTag,bpTag,dpTag].join();
        cells[key] = (cells[key] ?? 0)+1;
      }
  }

assert.deepEqual(cells, {
  '6,7,7,7,7': 64,
  '7,6,6,6,6': 4,
  '7,6,7,6,7': 32,
  '7,6,7,7,6': 16,
  '7,7,6,6,7': 8,
  '7,7,6,7,6': 8,
  '7,7,7,7,7': 1024,
});

const polynomial = leaves => specialization(leaves.map(value => value+1));
const plusBig = ([a,b],[c,d]) => [a+c,b+d];
const minusBig = ([a,b],[c,d]) => [a-c,b-d];
const timesBig = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c-b*d];
const powerBig = (z,n) => Array(n).fill(z).reduce(timesBig,[1n,0n]);
const pairBig = a => a.map(BigInt);
const omegaBig = [0n,1n], alphaBig = [1n,-1n];
const kappaBig = [1n,2n];
function jets(poly, degree) {
  const out = Array.from({length: degree+1}, () => [0n,0n]);
  for (let i=poly.length-1; i>=0; i--) {
    for (let j=degree; j>0; j--)
      out[j] = plusBig(timesBig(out[j],omegaBig),timesBig(out[j-1],alphaBig));
    out[0] = plusBig(timesBig(out[0],omegaBig),[poly[i],0n]);
  }
  return out;
}

let literalChecks = 0;
const literalOrders = new Set();
function checkLiteral(X, Y, expectOrder) {
  const p = polynomial(X), q = polynomial(Y);
  const { V, J, C4, C5, C6, delta } = comparison(X,Y);
  const variance = varianceDifference(Y.map(BigInt),X.map(BigInt));
  assert.equal(variance,12n*BigInt(V));
  assert.equal(2n*(q[11]-p[11]),BigInt(J));
  const first = jets(p,8), second = jets(q,8);
  const diff = second.map((value,i) => minusBig(value,first[i]));
  const T = X.reduce((sum,value) => sum+value,0);
  const common = powerBig(alphaBig,T);
  const leading = n => timesBig(pairBig(add(rootPower(2*n),[1,0])),powerBig(kappaBig,n));
  assert.deepEqual(diff.slice(0,4),Array.from({length:4},() => [0n,0n]));
  assert.deepEqual(diff[4],timesBig(timesBig(common,leading(4)),pairBig(C4)));
  if (isZero(C4)) {
    assert.deepEqual(diff[5],timesBig(timesBig(common,leading(5)),pairBig(C5)));
    if (isZero(C5))
      assert.deepEqual(diff[6],timesBig(timesBig(timesBig(common,leading(4)),alphaBig),pairBig(C6)));
  }
  const order = diff.findIndex(value => value.some(u => u !== 0n));
  if (expectOrder !== undefined) assert.equal(order,expectOrder);
  if (order > 0) literalOrders.add(order);
  if (expectOrder === 8) {
    const [,b,,d,e] = X, B = b+d, A = e+7;
    const sevenCount = leaves => indicator(leaves[1],7)+indicator(leaves[3],7);
    const D7 = scale(sevenCount(Y)-sevenCount(X),
      add(rootPower(A),scale(-1,rootPower(B-5))));
    const result = add(scale(3,add(delta(8),D7)),
      scale(-4*(3-b)*(d-e),rootPower(4+d)));
    assert.deepEqual(diff[8].map(u => 3n*u),timesBig(timesBig(common,leading(8)),pairBig(result)));
  }
  literalChecks++;
}

const fixedEvenPairs = [
  [[3,4,4,6,6],[3,6,6,4,4]],
  [[3,4,4,12,9],[3,12,8,4,5]],
  [[3,4,4,14,11],[3,14,8,4,7]],
  [[3,4,4,15,15],[3,15,8,4,11]],
];
for (const [X,Y] of fixedEvenPairs) {
  assert.equal(comparison(X,Y).V,0);
  assert.notEqual(comparison(X,Y).J,0);
  checkLiteral(X,Y);
}
for (const [X,Y,order] of [
  [[3,7,4,9,6],[3,6,6,10,4],4],
  [[3,11,4,7,10],[3,8,8,10,6],undefined],
  [[3,12,4,17,14],[3,13,8,16,10],8],
  [[3,12,4,14,11],[3,12,8,14,7],8],
]) checkLiteral(X,Y,order);

for (let ep=4; ep<=9; ep++) for (let b=5; b<=9; b++) for (let d=5; d<=9; d++)
  for (let bp=5; bp<=9; bp++) {
    const dp = b+d-bp;
    if (dp < 5 || dp > 9) continue;
    const h5 = (p,q) => indicator(p,5)+indicator(q,5);
    const k = 4+h5(b,d)-h5(bp,dp)-2*indicator(ep,4);
    checkLiteral([3,b,4,d,ep+k],[3,bp,4+k,dp,ep]);
  }

console.log({ residueChecks, residueCells: Object.keys(cells).length,
  residueSurvivors: Object.values(cells).reduce((sum,value) => sum+value,0), fixedEvenPairs: 4,
  literalChecks, literalOrders: [...literalOrders].sort() });
