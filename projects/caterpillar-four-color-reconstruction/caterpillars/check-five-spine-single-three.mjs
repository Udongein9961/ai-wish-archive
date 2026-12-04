import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import { fiveSpineExpansion } from './five-spine-cubic-expansion.mjs';
import { varianceDifference } from './check-four-long-spine.mjs';

function choose(n,k) {
  let result = 1n;
  for (let j=0n;j<k;j++) result = result*(n-j)/(j+1n);
  return result;
}

function readData(leaves,polynomial) {
  const [a,b,c,d,e] = leaves.map(BigInt);
  const A=a+c+e, B=b+d, T=A+B, x=a-e, y=b-d;
  const type = b===3n ? 'even' : c===3n ? 'center' : 'end';
  const correction = type==='even' ? choose(B,2n)+2n*T+15n : type==='center' ? 2n*T+14n : T+9n;
  const positiveNine = choose(B,2n)+2n*A+2n*B+13n;
  const positiveTen = choose(B,3n)+2n*choose(B,2n)+choose(A,2n)+A*B+10n*A+11n*B+c+14n;
  assert.equal(polynomial[8],B+3n+BigInt(type==='even'));
  const nine = type==='even' ? B+3n : type==='center' ? 4n : 2n;
  assert.equal(polynomial[9],positiveNine+nine);
  assert.equal(polynomial[10],positiveTen+correction);

  const varying = type==='even' ? 5n*x*x-4n*x*y+2n*(B-c-5n)*x :
    type==='center' ? 5n*x*x+3n*y*y-6n*x*y : 2n*y*y-4n*x*y-4n*y;
  const key = [type,A,B,c].join(',');
  const commonEleven = 4n*polynomial[11]-varying;
  return { type,A,B,T,x,y,key,commonEleven };
}

const groups = new Map();
let coefficientChecks = 0;
for (const site of [0,1,2]) {
  for (let mask=0;mask<256;mask++) {
    let bit = 0;
    const leaves = Array.from({ length:5 },(_,j) => j===site ? 3 : 7+(mask >> 2*bit++ & 3));
    if (site===2 && (leaves[0]>leaves[4] || (leaves[0]===leaves[4] && leaves[1]>leaves[3]))) continue;
    const polynomial = specialization(leaves.map(e => e+1));
    const { key,commonEleven } = readData(leaves,polynomial);
    if (groups.has(key)) assert.equal(commonEleven,groups.get(key));
    else groups.set(key,commonEleven);
    coefficientChecks++;
  }
}

const rho = [[1n,0n],[1n,1n],[0n,1n],[-1n,0n],[-1n,-1n],[0n,-1n]];
const add = ([a,b],[c,d]) => [a+c,b+d];
const mul = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c-b*d];
const scale = (n,[a,b]) => [n*a,n*b];
const zero = [0n,0n], alpha = [1n,-1n], u = [1n,2n];
const phase = n => rho[Number((n%6n+6n)%6n)];
function pow(value,n) {
  let result = [1n,0n];
  for (let i=0n;i<n;i++) result=mul(result,value);
  return result;
}

function cubicJet(poly,k) {
  const unscaled = poly.slice(Number(k)).reduce((sum,coeff,i) => {
    const n=BigInt(i);
    return add(sum,scale(coeff*choose(n+k,k),phase(2n*n)));
  },zero);
  return mul(pow(alpha,k),unscaled);
}

let seventhSeparations = 0;
for (const k of [1,4,7,10]) {
  const left = [13,3,1+15*k,3+10*k,3*k+7];
  const right = [7,3,1+15*k,3+10*k,3*k+13];
  const P = specialization(left.map(n => n+1)), Q = specialization(right.map(n => n+1));
  const { A,B,T } = readData(left,P);
  assert.deepEqual(P.slice(0,12),Q.slice(0,12));
  assert.equal(varianceDifference(left.map(BigInt),right.map(BigInt)),0n);
  const dif = P.map((p,i) => Q[i]-p);
  for (let j=0n;j<=6n;j++) assert.deepEqual(cubicJet(dif,j),zero);

  const a=BigInt(left[0]), next=BigInt(right[0]);
  const quadraticDifference = (next-a)*(a+next-(A-B+3n));
  const interior = scale(2n*quadraticDifference,mul(pow(u,3n),mul(pow(scale(2n,alpha),2n),phase(A-a))));
  const endpointTerm = mul(phase(1n),mul(pow(u,7n),add(phase(B),phase(A-7n))));
  const expected = mul(pow(alpha,T),add(interior,endpointTerm));
  assert.deepEqual(cubicJet(dif,7n),expected);
  assert.notDeepEqual(expected,zero);
  seventhSeparations++;
}

const { verify } = fiveSpineExpansion(3);
let expansions = 0;
for (let i=0;i<80;i++) {
  const leaves = Array.from({length:5},(_,j) =>3+((i*(3+2*j)+i*i+2*j*j)%15));
  verify(leaves,specialization(leaves.map(n => n+1)));
  expansions++;
}

console.log({ coefficientChecks, fixedSumProfiles:groups.size, seventhSeparations, threeLeafExpansionChecks:expansions });
