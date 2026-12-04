import assert from 'node:assert/strict';
import { roots, signedJet, varianceDifference } from './check-four-long-spine.mjs';
import { coefficientsThrough, wordsThrough } from './six-spine-coefficient-data.mjs';

const shapes=[[11n,11n,12n,11n,10n,12n],[17n,17n,18n,17n,16n,12n]];
const positive=wordsThrough(Array(6).fill(7),13);
const q13=e=>coefficientsThrough(positive,e,13)[13];
function* simplex(d,degree,prefix=[]) {
  if(!d) {yield prefix;return;}
  for(let r=0;r<=degree;r++) yield* simplex(d-1,degree-r,[...prefix,BigInt(r)]);
}
function leaves(A,B,K,c,b,r) {
  const d=c-1n+r,h=(K-c-d)/2n;
  return [A-c-h+b,b,c,d,h-b,B-b-d];
}
function coordinates([a,b,c,d,e,f]) {
  return [a+c+e,b+d+f,2n*(b+e)+c+d,c,b,d-c+1n];
}
const mod=(a,m)=>(a%m+m)%m;
const determinant=(e,phase)=>{
  const [A,B,K,c,b,r]=coordinates(e);
  const FW=19n*(A-B)-46n*(r+1n), GW=-4n*A+182n*B-31n*K-184n*b-58n*c+6n;
  const FI=phase===0?11n*A+13n*B-12n*K-36n*c-26n+10n*r:-A+B-18n*c+10n*r;
  const GI=phase===0?4n*A-98n*B+K+40n*b+334n*c-138n:16n*A-38n*B-11n*K+40n*b+130n*c-74n;
  return FI*GW-FW*GI;
};
let signedChecks=0, comparisons=0, residues=0;
for(const [phase,rep] of shapes.entries()){
  const base=coordinates(rep.map(n=>n+120n));
  const params=[...base,0n];
  const slope=signedJet(leaves(...base),roots[0])[2];
  const changes=base.map((_,i)=>signedJet(leaves(...base.with(i,base[i]+24n)),roots[0])[2]-slope);
  assert(changes[3]!==0n);
  for(const [i,r] of changes.entries()) if(i===4||i===5) assert.equal(r,0n);
  signedChecks+=7;
  for(const indices of simplex(7,2)){
    const [A,B,K,c,b,r,t]=params.map((n,i)=>n+24n*indices[i]);
    const x=leaves(A,B,K,c,b,r),y=leaves(A,B,K,c,b+t,-r);
    for(const e of [x,y]) assert(e.every((n,i)=>n>=7n&&mod(n-rep[i],12n)===0n));
    const Q=-6n*t*t+(-2n*A+2n*B+3n*K-12n*b-6n*c+5n+5n*r)*t+
      (4n*A-2n*B-5n*K+10n*b+16n*c-18n)*r;
    const W=82n*t*t+(40n*A-40n*B-41n*K+164n*b+82n*c-99n*r-99n)*t+
      (-56n*A+88n*B+58n*K-198n*b-238n*c+248n)*r;
    const I=phase===0?
      2n*t*t+(8n*A+8n*B-9n*K+4n*b-22n*c-19n+5n*r)*t+
        (-32n*B+2n*K+10n*b+106n*c-40n)*r:
      6n*t*t+(-3n*K+12n*b-30n*c-5n+15n*r)*t+
        (12n*A-36n*B-6n*K+30n*b+114n*c-56n)*r;
    assert.equal(2n*(q13(x)-q13(y)),Q);
    assert.equal(varianceDifference(x,y),-8n*W);
    const sx=signedJet(x,roots[1]),sy=signedJet(y,roots[1]);
    assert.deepEqual([sx[4]-sy[4],sx[5]-sy[5]],[(phase===0?4n:-4n)*I,-4n*I]);
    comparisons++;
  }
  const m=phase===0?16n:4n, want=phase===0?8n:2n;
  for(const e of [rep,...rep.map((n,i)=>rep.with(i,n+12n))]){
    assert.equal(mod(determinant(e,phase),m),want);
    residues++;
  }
}
assert.deepEqual([signedChecks,comparisons,residues],[14,72,14]);
console.log({signedChecks,comparisons,residues});
