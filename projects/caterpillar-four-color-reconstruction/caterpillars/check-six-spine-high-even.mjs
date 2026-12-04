import assert from 'node:assert/strict';
import { roots, signedJet, varianceDistance } from './check-four-long-spine.mjs';
import { specialization } from './coloring-polynomial.mjs';

const words = [];
function visits(word, weight) {
  if (word.length === 6) {
    if (weight >= 10 && weight <= 13) words.push({ word, weight });
    return;
  }
  for (let c = 1; c <= 3; c++) {
    if (word.at(-1) !== c && weight + c <= 13) visits([...word, c], weight + c);
  }
}
visits([], 0);

function firstCoefficients(p1,p2,p3) {
  const L=p2+p3, M=p1+p3;
  return [1n,L,L*(L-1n)/2n+M,L*(L-1n)*(L-2n)/6n+L*M-p3+p1+p2];
}

function tenthThroughThirteenthWords(leaves) {
  return words.reduce((sum,{word,weight}) => {
    const loads=[0n,0n,0n];
    word.forEach((c,i)=>{loads[c-1]+=leaves[i];});
    return sum+firstCoefficients(...loads)[13-weight];
  },0n);
}

function* simplex(base,remaining,i=0) {
  if (i===base.length) {
    yield base;
    return;
  }
  for (let n=0;n<=remaining;n++) yield* simplex(base.with(i,base[i]+4n*BigInt(n)),remaining-n,i+1);
}

function invariantRow(T,K,h,w,x,z) {
  const q=-10n*K*h+K*z*z-2n*T*h+11n*h*h+14n*h-4n*w*x-4n*w*z+
    3n*x*x+4n*x*z+2n*z*z;
  const v=-488n*K*h+128n*T*h+556n*h*h-192n*h-168n*w*x-144n*w*z+
    164n*x*x+96n*x*z+180n*z*z;
  const d=52n*K*h-64n*T*h+2n*h*h-64n*h-76n*w*x+16n*w*z+
    22n*x*x-32n*x*z-62n*z*z;
  return [q,v,d];
}

let formulas=0, literalPolynomials=0;
for (const [T,K,h,w,x,z] of simplex([180n,120n,32n,0n,0n,0n],3)) {
  const s1=T-K+h, s3=K-2n*h, y=x+z-w;
  const leaves=[s1+x,h+y,s3+z,s3-z,h-y,s1-x].map(n=>n/2n);
  assert(leaves.every(n=>n>=10n && n%2n===0n));
  const [Q,V,D]=invariantRow(T,K,h,w,x,z);
  const q0=2n*K**3n+6n*K*K+12n*K*T-20n*K+3n*T**3n+132n*T*T+
    9n*T*w*w+876n*T-6n*w*w+480n;
  const v0=184n*K*K-224n*K*T+336n*K+121n*T*T-1092n*T+126n*w*w+7380n;
  const d0=-40n*K*K+32n*K*T+104n*K-10n*T*T-641n*T-35n*w*w-1342n;
  const partial=tenthThroughThirteenthWords(leaves);
  assert.equal(24n*partial,6n*Q+q0);
  assert.equal(varianceDistance(leaves,6),V+v0);
  assert.equal(signedJet(leaves,roots[0])[4],D+d0);
  if (formulas%7===0) {
    const poly=specialization(leaves.map(n=>Number(n)+1));
    let alternating=0n;
    for (const sum of [(T+w)/2n,(T-w)/2n]) {
      const other=T-sum;
      alternating+=sum*(sum-1n)*(sum-2n)*(sum-3n)/24n+sum*(sum-1n)*other/2n+
        other*(other-1n)/2n+sum*(sum-1n)+sum*other;
    }
    assert.equal(poly[13],partial+alternating);
    const exactD=poly.reduce((out,p,j)=>j<2?out:out+(-1n)**BigInt(j)*BigInt(j*(j-1)/2)*p,0n);
    assert.equal(exactD,D+d0);
    literalPolynomials++;
  }
  formulas++;
}

let fourthRootChecks=0, fourthRootPolynomials=0;
for (let profile=0; profile<64; profile++) {
  const rep=Array.from({length:6},(_,i)=>2n*BigInt((profile>>i)&1));
  const T=rep.reduce((sum,n)=>sum+n,0n);
  if (T%4n!==0n || rep[2]!==rep[3]) continue;
  const sameEdgePhase=(rep[0]+rep[1])%4n===0n;
  const expected=leaves=>{
    const total=leaves.reduce((sum,n)=>sum+n,0n), center=leaves[2]+leaves[3];
    return sameEdgePhase ? 6n*total+20n-8n*center : 6n*total-12n-24n*center;
  };
  for (const leaves of [rep,...rep.map((n,j)=>rep.with(j,n+4n))]) {
    assert.deepEqual(signedJet(leaves,roots[1]).slice(0,4),[0n,0n,0n,expected(leaves)]);
    fourthRootChecks++;
  }
  const leaves=rep.map(n=>12n+n);
  const poly=specialization(leaves.map(n=>Number(n)+1));
  const Im=poly.reduce((out,p,j)=>j%2===0 ? out+(-1n)**BigInt((j+2)/2)*BigInt(j)*p : out,0n);
  assert.equal(Im,expected(leaves));
  fourthRootPolynomials++;
}

let parityChecks=0;
for (let profile=0;profile<64;profile++) {
  const leaves=Array.from({length:6},(_,i)=>BigInt((profile>>i)&1));
  assert.equal(signedJet(leaves,roots[0])[0]===972n,profile===63);
  parityChecks++;
}
let oddIdentityChecks=0, oddLiteralPolynomials=0;
for (const leaves of simplex(Array(6).fill(13n),2)) {
  const T=leaves.reduce((sum,n)=>sum+n,0n);
  const h=leaves[1]+leaves[4], K=2n*h+leaves[2]+leaves[3];
  const W=varianceDistance(leaves,6);
  const D=signedJet(leaves,roots[0])[4];
  assert.equal(2n*D-13n*W,2560n*h-4480n*K+2187n*T*T+37402n*T-21856n);
  if (oddIdentityChecks%4===0) {
    const poly=specialization(leaves.map(n=>Number(n)+1));
    assert.equal(poly.reduce((out,p,j)=>out+(-1n)**BigInt(j)*p,0n),972n);
    assert.equal(poly.reduce((out,p,j)=>j<2?out:out+(-1n)**BigInt(j)*BigInt(j*(j-1)/2)*p,0n),D);
    oddLiteralPolynomials++;
  }
  oddIdentityChecks++;
}

let fiveLeafCorrections=0;
function choose2(n) { return n*(n-1n)/2n; }
function choose3(n) { return n*(n-1n)*(n-2n)/6n; }
function weightedCount(leaves,n) {
  return leaves.reduce((sum,e,i)=>sum+(e===n ? (i===0 || i===5 ? 1n : 2n) : 0n),0n);
}
for (let i=0;i<24;i++) {
  const leaves=Array.from({length:6},(_,k)=>BigInt(((i+k*i+k*k)%4===0)?5:7+2*((i+k)%6)));
  const [a,b,c,d,e,f]=leaves;
  const A=a+c+e, B=b+d+f, T=A+B, h=b+e, K=2n*h+c+d, z=c-d;
  const P=specialization(leaves.map(n=>Number(n)+1));
  const cleanJ12=2n*(choose3(A)+choose3(B)+2n*A*B+21n*T+3n*choose2(A)+3n*choose2(B)+32n)
    +K*K-2n*K+z*z-4n*h;
  const fives=weightedCount(leaves,5n);
  assert.equal(P[11],choose2(A)+choose2(B)+4n*T+2n*K+20n);
  assert.equal(2n*P[12],cleanJ12+2n*fives);
  fiveLeafCorrections++;
}

let sevenLeafDirections=0;
for (const [end,middle] of [[52n,38n],[52n,42n],[52n,46n],[56n,34n],[60n,34n],[64n,34n]]) {
  for (const center of [52n,56n,60n]) {
    const makeLeaves=x=>{
      const y=x-54n, z=38n;
      return [end+x,middle+y,center+z,center-z,middle-y,end-x].map(n=>n/2n);
    };
    const X=makeLeaves(34n), Y=makeLeaves(38n);
    const PX=specialization(X.map(n=>Number(n)+1)), PY=specialization(Y.map(n=>Number(n)+1));
    assert(X.concat(Y).every(n=>n>=7n && n%2n===1n));
    assert.equal(varianceDistance(X,6),varianceDistance(Y,6));
    assert.deepEqual(PX.slice(0,14),PY.slice(0,14));
    assert.equal(4n*(PY[14]-PX[14]),8n*(-75n*end+56n*middle-179n)
      +4n*(weightedCount(Y,7n)-weightedCount(X,7n)));
    assert.notEqual(PX[14],PY[14]);
    sevenLeafDirections++;
  }
}

assert.equal(formulas,84);
assert.equal(fourthRootChecks,112);
assert.equal(oddIdentityChecks,28);
console.log({formulas,literalPolynomials,fourthRootChecks,fourthRootPolynomials,
  parityChecks,oddIdentityChecks,oddLiteralPolynomials,fiveLeafCorrections,sevenLeafDirections});
