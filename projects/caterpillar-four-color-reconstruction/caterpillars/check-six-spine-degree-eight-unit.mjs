import assert from 'node:assert/strict';
import { leadingTerms,roots,signedJet,varianceDifference,integerLattice } from './check-four-long-spine.mjs';
import { addEquation,substitute } from './verify-seven-mark-energy.mjs';
import { specialization } from './coloring-polynomial.mjs';

const direction=[0n,-5n,2n,8n,-2n,-3n];
function moved(x,t) { return x.map((n,i)=>n+t*direction[i]); }
function sums(leaves) {
  const [a,b,c,d,e,f]=leaves;
  const A=a+c+e, B=b+d+f, K=4n*b-2n*c+3n*d;
  return {A,B,K,u:2n*b+d,v:d};
}
function E(A,B,K,U,V) { return -56n*A+32n*B-20n*K-4n*U+70n*V+208n; }
function F(A,B,K,U,V) { return -396n*A-192n*B-252n*K+156n*U+750n*V+588n; }

const statuses={value:0,inconsistent:0,emptyLattice:0};
for (let mask=0;mask<32;mask++) for (const s of [0n,2n]) {
  const rep=[1n,...Array.from({length:5},(_,j)=>7n+2n*BigInt(mask>>j&1))];
  if (sums(rep).A%4n!==1n) continue;
  const iRoot=roots[1];
  if (signedJet(rep,iRoot)[0]!==signedJet(moved(rep,s),iRoot)[0]) {
    statuses.value++;
    continue;
  }
  function equations(x,t) {
    const {A,B,K,u,v}=sums(x), U=2n*u-2n*t, V=2n*v+8n*t;
    const S=signedJet(x,iRoot);
    if (s===2n) {
      return [E(A,B,K,U,V),F(A,B,K,U,V),signedJet(moved(x,t),iRoot)[3]-S[3]];
    }
    const at4=signedJet(moved(x,4n),iRoot), at8=signedJet(moved(x,8n),iRoot);
    const l=at4[3]-S[3], q0=at4[4]-S[4], q1=at8[4]-S[4], slope=q1-2n*q0;
    assert.equal(slope%8n,0n);
    return [E(A,B,K,U,V),F(A,B,K,U,V),l,q0+(t-4n)*(slope/8n)];
  }
  const base=equations(rep,s);
  const columns=Array.from({length:6},(_,j)=>{
    const next=equations(j<5?rep.with(j+1,rep[j+1]+4n):rep,j<5?s:s+4n);
    return next.map((v,k)=>v-base[k]);
  });
  let rows=[];
  for (const [i,v] of base.entries()) {
    const row=[v,...columns.map(c=>c[i])];
    if (substitute(rows,row,1n).exponent.every(w=>w===0n)) continue;
    rows=addEquation(rows,row);
    if (!rows) break;
  }
  if (!rows) { statuses.inconsistent++; continue; }
  assert.equal(integerLattice(rows,6),null);
  statuses.emptyLattice++;
}
assert.deepEqual(statuses,{value:8,inconsistent:8,emptyLattice:16});

function* simplex(base,depth,index=1) {
  if(index===base.length){yield base;return;}
  for(let n=0;n<=depth;n++)yield* simplex(base.with(index,base[index]+2n*BigInt(n)),depth-n,index+1);
}
let coefficientChecks=0;
for (const x of simplex([1n,17n,17n,19n,21n,23n],4)) {
  const {A,B,K,u,v}=sums(x);
  const P=specialization(x.map(e=>Number(e)+1));
  assert.equal(P[8],1n);
  assert.equal(P[9],A+5n);
  assert.equal(2n*P[10],A*A+5n*A+6n*B+50n);
  assert.equal(6n*P[11],A**3n+6n*A*A+6n*A*B+113n*A+6n*B*B+84n*B+6n*K+204n);
  const Q=-4n*A*u-8n*A*v+4n*B*v-6n*K*u-4n*K*v+
    6n*u*u+2n*u*v+8n*u+9n*v*v+28n*v;
  const common=A**4n+6n*A**3n+12n*A*A*B+215n*A*A+180n*A*B+48n*A*K+570n*A+
    8n*B**3n+120n*B*B-24n*B*K+1000n*B+18n*K*K-84n*K+1440n;
  assert.equal(24n*P[12],6n*Q+common);
  const y=moved(x,2n), rhs=sums(y);
  const PY=specialization(y.map(e=>Number(e)+1));
  assert.equal(4n*(PY[12]-P[12]),2n*E(A,B,K,u+rhs.u,v+rhs.v));
  assert.equal(varianceDifference(y,x),8n*F(A,B,K,u+rhs.u,v+rhs.v));
  coefficientChecks++;
}

let corrections=0;
for (const b of [3,5,7]) for (const c of [3,5,7]) for (const d of [3,5,7]) {
  for (const e of [3,5,7]) for (const f of [3,5,7]) {
    const x=[1,b,c,d,e,f].map(BigInt), A=x[0]+x[2]+x[4], B=x[1]+x[3]+x[5];
    const P=specialization(x.map(n=>Number(n)+1));
    assert.equal(P[9],A+5n+BigInt(Number(c===3)+Number(e===3)));
    if ([b,c,d,e,f].every(n=>n>=5)) {
      const K=sums(x).K;
      assert.equal(6n*P[11],A**3n+6n*A*A+6n*A*B+113n*A+6n*B*B+84n*B+6n*K+204n
        +6n*BigInt(Number(c===5)+Number(e===5)));
    }
    if (b!==3&&d!==3&&f!==3&&c===7&&e===7) {
      const {K,u,v}=sums(x);
      const Q=-4n*A*u-8n*A*v+4n*B*v-6n*K*u-4n*K*v+
        6n*u*u+2n*u*v+8n*u+9n*v*v+28n*v;
      const constant=A**4n+6n*A**3n+12n*A*A*B+215n*A*A+180n*A*B+48n*A*K+570n*A+
        8n*B**3n+120n*B*B-24n*B*K+1000n*B+18n*K*K-84n*K+1440n;
      const C=BigInt(2*Number(b===5)+6*Number(d===5)+3*Number(f===5));
      assert.equal(24n*P[12],6n*Q+constant+24n*C);
    }
    corrections++;
  }
}

let masks=0;
function checkBounds(prefix=[]) {
  if (prefix.length===6) {
    const [degree,coefficient]=leadingTerms(prefix);
    const expected=x=>x[0]===1&&x[1]>=2&&x[2]>=3&&x[3]>=2&&x[4]>=3&&x[5]>=2;
    assert.equal(degree===8&&coefficient===1,expected(prefix)||expected(prefix.toReversed()));
    masks++;
    return;
  }
  for(let n=Number(prefix.length===0||prefix.length===5);n<=4;n++)checkBounds([...prefix,n]);
}
checkBounds();
console.log({statuses,coefficientChecks,corrections,masks});
