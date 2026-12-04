import assert from 'node:assert/strict';
import { roots, signedJet, varianceDistance } from './check-four-long-spine.mjs';
import { specialization } from './coloring-polynomial.mjs';
import { coefficientsThrough, wordsThrough } from './six-spine-coefficient-data.mjs';
import { signedFourthSeries } from './six-spine-signed-higher-jet.mjs';

function* compositions(total, dimension, prefix = []) {
  if (dimension === 1) {
    yield [...prefix, total];
    return;
  }
  for (let i = 0; i <= total; i++) yield* compositions(total-i, dimension-1, [...prefix,i]);
}
function* simplex(degree, dimension) {
  for (let i=0; i<=degree; i++) yield* compositions(i, dimension);
}
const words = new Map([4,5,6].map(a=>[a,wordsThrough([a,7,7,7,7,7],13)]));
function observations(leaves) {
  const [a,b,c,d,e,f]=leaves;
  const A=a+c+e, B=b+d+f, h=b+e, z=c-d, K=2n*h+c+d;
  const Z=z*z-4n*h;
  const W=varianceDistance(leaves, 6), D=signedJet(leaves,roots[0])[4];
  const [I,V]=signedJet(leaves,roots[1]).slice(4);
  const Q=4n*coefficientsThrough(words.get(Number(a)),leaves,13)[13]-K*Z;
  return [W,D,I,Q,Z,V,A,B,K,h,z];
}
const Wpart=(a,A,B,K,h,z)=>4n*(156n*A*h-60n*A*z+72n*B*h+12n*B*z-204n*K*h+24n*K*z+
  180n*h*h-24n*h*z-(48n+164n*a)*h+45n*z*z+48n*a*z);
const Qpart=(a,A,K,h,z)=>2n*(4n*A*h-4n*A*z-6n*K*h+2n*K*z+7n*h*h-2n*h*z+(7n-6n*a)*h+z*z+4n*a*z);

const cases = [
  {
    base:[4n,11n,11n,11n,11n,16n],
    identities:([W,D,,Q,Z],A,B,K,h,z)=>[
      [-3n*W-2n*D+216n*Z+144n*Q, -96n*((44n+15n*A+6n*B-9n*K)*h+3n*(A-B)*z)],
    ],
  },
  {
    base:[4n,9n,8n,8n,9n,16n],
    identities:([W,D,I,Q,Z],A,B,K,h,z)=>[
      [-25n*W-224n*D-92n*I+2580n*Z,48n*((1352n*A+653n*B-845n*K+6441n)*h+96n*(A-B)*z)],
      [2n*D+I+10n*Q,-4n*((157n*A+83n*B-100n*K+661n)*h+11n*(A-B)*z)],
    ],
  },
  {
    base:[4n,8n,11n,11n,8n,16n],
    identities:([W,D,I,Q,Z],A,B,K,h,z)=>[
      [-23n*W-78n*D-252n*I+14784n*Z,64n*((504n*A+504n*B-252n*K-2321n)*h+210n*(A-B)*z)],
      [-1817n*W+1230n*D-5124n*I+88704n*Q,-64n*((22092n*A+13776n*B-10584n*K-104929n)*h+2814n*(A-B)*z)],
    ],
  },
  {
    base:[4n,9n,10n,10n,9n,16n],
    identities:([W,D,I,Q,Z],A,B,K,h,z)=>[
      [W-50n*D+86n*I+204n*Q,8n*((2037n*A+555n*B-996n*K-4019n)*h+195n*(A-B)*z)],
      [-7n*W+44n*D-92n*I+612n*Z,-16n*((984n*A+285n*B-477n*K-3127n)*h+96n*(A-B)*z)],
    ],
  },
  {
    base:[4n,11n,9n,9n,11n,16n],
    identities:([W,D,,Q,Z,V],A,B,K,h,z)=>[
      [3n*W-82n*D+72n*V+576n*Q,-192n*((156n*A+72n*B-96n*K+530n)*h+15n*(A-B)*z)],
      [-15n*W+74n*D-72n*V+864n*Z,192n*((126n*A+60n*B-78n*K+442n)*h+9n*(A-B)*z)],
    ],
  },
  {
    base:[4n,11n,8n,8n,11n,16n],
    identities:([W,D,I,Q,Z],A,B,K,h,z)=>[
      [-13n*W-38n*D-86n*I+788n*Q,-8n*((-179n*A+851n*B-220n*K-13547n)*h+299n*(A-B)*z)],
      [-9n*W+4n*D+92n*I+2364n*Z,48n*((104n*A+167n*B-111n*K-1157n)*h+64n*(A-B)*z)],
    ],
  },
  {
    base:[5n,14n,10n,10n,14n,17n],
    identities:([W,D,I,Q,Z],A,B,K,h,z)=>[
      [-849n*W-1498n*D+3300n*I+89328n*Q,96n*((-7607n*A-745n*B+4208n*K+47817n)*h+761n*(A-B)*z)],
      [-227n*W+222n*D-12n*I+44664n*Z,32n*((1362n*A-1413n*B+15n*K-9380n)*h+12n*(A-B)*z)],
    ],
  },
  {
    base:[6n,15n,10n,10n,15n,18n],
    identities:([W,D,I,Q,Z],A,B,K,h,z)=>[
      [-13n*W-38n*D-86n*I+788n*Q,-8n*((-179n*A+851n*B-220n*K-17351n)*h+299n*(A-B)*z)],
      [-9n*W+4n*D+92n*I+2364n*Z,48n*((104n*A+167n*B-111n*K-1203n)*h+64n*(A-B)*z)],
    ],
  },
  {
    base:[6n,21n,10n,10n,21n,18n],
    identities:([W,D,I,Q,Z],A,B,K,h,z)=>[
      [2n*D+I+10n*Q,-4n*((157n*A+83n*B-100n*K+1113n)*h+11n*(A-B)*z)],
      [-25n*W-224n*D-92n*I+2580n*Z,16n*((4056n*A+1959n*B-2535n*K+31789n)*h+288n*(A-B)*z)],
    ],
  },
];

// At fixed phase these observations have total degree at most four.
// Extending leaves to negative integers does not change the fixed template.
let comparisonChecks=0, fullChecks=0;
for (const {base,identities} of cases) for (const p of simplex(4,7)) {
  const x=base.map((e,i)=>i===0?e:e+4n*BigInt(p[i-1]));
  const u=BigInt(p[5]), v=BigInt(p[6]);
  const y=x.map((e,i)=>e+[0n,4n*v,4n*(v-u),-4n*(v+u),4n*(u-v),4n*u][i]);
  const a=observations(x),b=observations(y),d=b.map((e,i)=>e-a[i]);
  const [A,B,K,h,z]=a.slice(6);
  const dh=4n*u,dz=8n*v;
  assert.deepEqual(d.slice(6),[0n,0n,0n,dh,dz]);
  assert.equal(d[0],Wpart(x[0],A,B,K,h+dh,z+dz)-Wpart(x[0],A,B,K,h,z));
  assert.equal(d[3],Qpart(x[0],A,K,h+dh,z+dz)-Qpart(x[0],A,K,h,z));
  for(const [left,right] of identities(d,A,B,K,dh,dz))assert.equal(left,right);
  comparisonChecks++;
}
const endpointSamples=cases.map(c=>c.base).concat([5n,6n].map(a=>[a,11n,12n,13n,14n,15n]));
for(const base of endpointSamples) for(const [u,v] of [[1n,0n],[0n,1n]]){
  const x=base.map((e,i)=>i===0?e:e+12n);
  const y=x.map((e,i)=>e+[0n,4n*v,4n*(v-u),-4n*(v+u),4n*(u-v),4n*u][i]);
  const [P,R]=[x,y].map(leaves=>specialization(leaves.map(e=>Number(e)+1)));
  const a=observations(x),b=observations(y),d=b.map((e,i)=>e-a[i]);
  assert.equal(P[11],R[11]);
  assert.equal(2n*(R[12]-P[12]),d[4]);
  assert.equal(4n*(R[13]-P[13])-a[8]*d[4],d[3]);
  fullChecks+=2;
}

const base=cases[0].base.slice(1);
const factorial=[1n,1n,2n,6n];
const choose=[[1,0,0,0],[1,1,0,0],[1,2,1,0],[1,3,3,1]];
const multiply=(a,b)=>a*b;
const newton=[];
for(const p of simplex(3,5)){
  const leaves=[4n,...base.map((e,i)=>e+12n*BigInt(p[i]))];
  let value=signedFourthSeries(leaves,1)[3][1];
  for(const [q,coefficient] of newton) value-=coefficient*BigInt(q.map((n,i)=>choose[p[i]][n]).reduce(multiply,1));
  newton.push([p,value]);
}
// Evaluate the interpolated cubic at rational leaf counts N/d, while
// keeping its phase fixed. The return value is 6(12d)^3 times the cubic.
function scaledCubic(N,d) {
  const denominator=12n*d;
  return newton.reduce((total,[powers,coefficient])=>{
    const weight=6n/powers.map(n=>factorial[n]).reduce(multiply,1n);
    const factors=powers.flatMap((n,i)=>Array.from({length:n},(_,j)=>N[i]-base[i]*d-BigInt(j)*denominator));
    return total+weight*coefficient*factors.reduce(multiply,1n)*denominator**BigInt(3-factors.length);
  },0n);
}
function primitiveCubic(L,m,n) {
  return L*L*(47n*m**4n+234n*m**3n+307n*m*m+244n*m+124n)+
    L*(96n*m**4n-4104n*m**3n-23976n*m*m-27680n*m-9440n)-
    n*n*(9216n*m**3n+46080n*m*m+73728n*m+36864n)-
    2496n*m**3n-230784n*m*m-705792n*m-746560n;
}
let cubicChecks=0;
for(const p of simplex(9,3)){
  const [L,m,n]=p.map(k=>BigInt(k+1));
  const d=24n*(m+2n);
  const A=-17n*L*m*m-11n*L*m-2n*L-72n*m*m+1136n*m+1096n;
  const B=A+(L*m*d)/6n;
  const numerator=44n*d+15n*A+6n*B-L*d;
  // Use a common denominator 18d so the phase polynomial is always
  // evaluated exactly, including at nonintegral interpolation points.
  const K=2n*numerator;
  const F=72n*m*(-L*m-6n*m+49n);
  const H=K-18n*A-18n*B+144n*d+F;
  const d18=18n*d;
  const transformed=sign=>{
    const h=H+sign*2n*m*n*d18;
    const z=(m+sign*4n*n)*d18;
    const b=(K+z-36n*A+8n*d18)/2n;
    const c=(K+z)/2n-h;
    return [b,c,c-z,h-b,18n*(A+B)-4n*d18+h-K];
  };
  const diff=scaledCubic(transformed(1n),d18)-scaledCubic(transformed(-1n),d18);
  assert.equal(3n*diff,6n*(12n*18n*24n)**3n*(m+2n)*m*n*primitiveCubic(L,m,n));
  cubicChecks++;
}
console.log({comparisonChecks,cubicChecks,fullChecks});
