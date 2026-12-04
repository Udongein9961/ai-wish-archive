import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';

const ind = (a,b) => Number(a === b);
function statistics([a,b,c,d,e]) {
  const A = a+c+e, B = b+d;
  const h5 = ind(b,5)+ind(d,5), h6 = ind(b,6)+ind(d,6);
  const end = ind(a,5)+ind(e,5);
  const x = a-e, y = b-d;
  // Twice J11 after subtracting the term depending only on A and B.
  const reduced = 3*c*(c+1)+2*x*x+y*y-2*x*y+2*((B+3)*h5+h6+2*end+4*ind(c,5));
  return { A, B, c, effective: c+h5, reduced, moment: variance([a,b,c,d,e]) };
}

function variance(leaves) {
  const v = leaves.map(e => e-3);
  return v.reduce((sum,a,i) => sum + v.reduce((total,b,j) => {
    const d = Math.abs(i-j);
    return total + a*b*(-1)**d*3**(4-d);
  },0),0);
}

function* interval(lo,hi) {
  for (let value = lo; value <= hi; value++) yield value;
}

const tiny = new Map();
let tinyCount = 0;
for (const a of interval(5,10)) for (const b of interval(5,10))
  for (const c of interval(5,10)) for (const d of interval(5,10)) for (const e of interval(5,10)) {
    if (a > e || (a === e && b > d)) continue;
    const leaves = [a,b,c,d,e], { A,B,effective,reduced,moment } = statistics(leaves);
    const key = [A,B,effective,reduced,moment].join(',');
    const seen = tiny.get(key) ?? [];
    assert(!seen.includes(c));
    seen.push(c);
    tiny.set(key,seen);
    assert(seen.length <= 2);
    tinyCount++;
  }

const pairs = [];
let crossCandidates = 0;
const limit = 26;
for (const A of interval(15,3*limit)) for (const B of interval(12,limit+5)) {
  const index = new Map();
  for (const c of interval(5,limit)) for (const a of interval(5,limit)) {
    const e = A-c-a;
    if (e < 5 || e > limit) continue;
    const X = [a,5,c,B-5,e];
    const { reduced,moment } = statistics(X);
    const key = [c+1,reduced,moment].join(',');
    assert(!index.has(key));
    index.set(key,X);
  }
  for (const c of interval(6,limit)) for (const b of interval(6,Math.floor(B/2))) {
    const d = B-b;
    if (d > limit) continue;
    for (const a of interval(5,limit)) {
      const e = A-c-a;
      if (e < 5 || e > limit || (b === d && a > e)) continue;
      const Y = [a,b,c,d,e];
      const { reduced,moment } = statistics(Y);
      const X = index.get([c,reduced,moment].join(','));
      crossCandidates++;
      if (X) pairs.push([X,Y]);
    }
  }
}
assert.equal(pairs.length,36);

// Work in Z[omega], where omega^2 + omega + 1 = 0 and rho = 1 + omega.
const phases = [[1n,0n],[1n,1n],[0n,1n],[-1n,0n],[-1n,-1n],[0n,-1n]];
const rho = n => phases[((n%6)+6)%6];
const omega = rho(2), omega2 = rho(4), zero = [0n,0n], G = [1n,-1n];
const add = (...p) => p.reduce(([a,b],[c,d]) => [a+c,b+d],zero);
const mul = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c-b*d];
const scale = (k,[a,b]) => [BigInt(k)*a,BigInt(k)*b];
const isZero = ([a,b]) => a === 0n && b === 0n;

let phaseChecks = 0, secondOrders = 0;
for (const A of interval(18,29)) for (const B of interval(12,23)) for (const a of interval(8,19)) {
  const V = rho(B-5), W = rho(A-a), UV = rho(B-5+a), UW = rho(A);
  const head = add(W,UV,scale(-1,rho(B)),scale(-1,rho(A-5)));
  const constant = add(V,mul(omega,head),mul(omega2,UW));
  const first = add(head,scale(2,mul(omega,UW)));
  const bothZero = isZero(constant) && isZero(first);
  assert.equal(bothZero,Math.abs((A-B)%6) === 3 && (a%6 === 0 || a%6 === 2));
  if (bothZero) {
    const bracket = add(scale(B-5,V),mul(omega,add(scale(A-a,W),scale(B-5+a,UV),
      scale(-B,rho(B)),scale(5-A,rho(A-5)))),mul(omega2,scale(A,UW)));
    const coefficientTimesG = add(mul(G,UW),scale(2,bracket));
    const expected = a%6 === 0 ? 9-2*a : 2*(B-A+a)-1;
    assert.deepEqual(coefficientTimesG,scale(expected,mul(G,rho(B))));
    assert(!isZero(coefficientTimesG));
    secondOrders++;
  }
  phaseChecks++;
}

function binomial(n,k) {
  let out = 1n;
  for (let i = 0; i < k; i++) out = out*BigInt(n-i)/BigInt(i+1);
  return out;
}

function omegaJet(poly,order) {
  const phase = [rho(0),rho(2),rho(4)];
  return poly.slice(order).reduce((r,coefficient,k) =>
    add(r,scale(coefficient*binomial(k+order,order),phase[k%3])),zero);
}

let equalFifth = 0;
for (const [X,Y] of pairs) {
  const k = ind(Y[1],6)+ind(Y[3],6);
  const ends = ind(Y[0],5)+ind(Y[4],5)-ind(X[0],5)-ind(X[4],5);
  assert.equal((X[2]+k+2*ends-1)%4,0);
  const [P,Q] = [X,Y].map(values => specialization(values.map(a => a+1)));
  assert.deepEqual(P.slice(0,12),Q.slice(0,12));
  assert.notEqual(P[12],Q[12]);
  const diff = P.map((p,i) => p-(Q[i]??0n));
  if (isZero(omegaJet(diff,5))) equalFifth++;
}
assert.equal(equalFifth,8);
const witness = [[18,5,20,9,8],[7,6,21,8,18]];
const [P,Q] = witness.map(values => specialization(values.map(a => a+1)));
const diff = P.map((p,i) => p-(Q[i]??0n));
for (const i of interval(0,5)) assert(isZero(omegaJet(diff,i)));
assert.deepEqual(P.slice(7,12),[1n,17n,224n,2874n,34741n]);
assert.deepEqual([P[12],Q[12]],[374809n,374207n]);

console.log({ tinyCount,crossCandidates,crossTies:pairs.length,equalFifth,phaseChecks,secondOrders });
