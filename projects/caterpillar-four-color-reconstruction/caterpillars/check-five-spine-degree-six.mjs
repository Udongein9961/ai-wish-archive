import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import {
  evaluate, integerLattice, leadingTerms, moduli, normalizedJet, permitsResidue,
  quadraticCoefficients, rationalSystem, roots, signedJet, varianceDifference
} from './check-four-long-spine.mjs';
import { equalForms } from './check-five-spine-low-degree.mjs';
import { affinePairUnitLiftingPrime, unitLiftRows, unitLiftingPrime } from './leaf-exponent-lifting.mjs';
import { cubicQuadraticJet } from './cubic-quadratic-jet.mjs';
import { gcd } from './verify-seven-mark-energy.mjs';
import { refineQuadraticChart } from './quadratic-affine-refinement.mjs';

const cutoff = 5;
const period = 12;
const maximum = cutoff+period-1;
const zeros = size => Array(size).fill(0n);
const mod = (n, p) => ((n % p)+p) % p;
const sites = leaves => leaves.flatMap((e,i) => e >= cutoff ? [i] : []);

function qualifies([a,b,c,d,e]) {
  return b+d>=3 && a+c>=2 && c+e>=2 && a+c+e>=4 &&
    (b===1 || d===1 || c===0 || a+c===2 || c+e===2 || a+e===2);
}

function* proper(word = []) {
  if (word.length === 5) yield word;
  else for (let color=0; color<4; color++)
    if (word.at(-1) !== color) yield* proper([...word,color]);
}

const words = [...proper()].map(word => ({
  sum: word.reduce((a,b) => a+b,0),
  zero: word.flatMap((c,i) => c===0 ? [i] : []),
  linear: word.flatMap((c,i) => c!==1 ? [i] : []),
  quadratic: word.flatMap((c,i) => c!==2 ? [i] : []),
  overlaps: word.flatMap((c,i) => c===0||c===3 ? [i] : []),
  cubic: word.flatMap((c,i) => c===1||c===2 ? [i] : []),
}));
const shortWords = new Map();
function eighthData(leaves) {
  const clipped = leaves.map(e => Math.min(e,cutoff));
  const key = clipped.join();
  if (!shortWords.has(key)) shortWords.set(key, words.flatMap(word => {
    const rest = 8-word.sum-word.zero.reduce((sum,i) => sum+clipped[i],0);
    if (rest<0) return [];
    assert(rest<=2 && word.zero.every(i => clipped[i]<cutoff));
    return [[rest,word.linear,word.quadratic]];
  }));
  return shortWords.get(key);
}

const sumSites = (values, positions, zero = 0n) =>
  positions.reduce((sum,i) => sum+values[i],zero);

function eighth(values, data) {
  return data.reduce((result,[rest,linear,quadratic]) => {
    if (rest===0) return result+1n;
    const L = sumSites(values,linear);
    return result+(rest===1 ? L : L*(L-1n)/2n+sumSites(values,quadratic));
  },0n);
}

function ninthData(representative) {
  const terms=words.flatMap(word=>{
    const degree=word.sum+sumSites(representative,word.zero,0);
    return degree>9 ? [] : [[9-degree,word]];
  });
  if (terms.some(([,word])=>word.zero.some(i=>representative[i]>=cutoff))) return null;
  return terms;
}

function ninth(leaves, terms) {
  return terms.reduce((sum,[degree,word])=>{
    if (degree===0) return sum+1n;
    const L=sumSites(leaves,word.linear);
    if (degree===1) return sum+L;
    const M=sumSites(leaves,word.quadratic);
    if (degree===2) return sum+L*(L-1n)/2n+M;
    assert.equal(degree,3);
    return sum+L*(L-1n)*(L-2n)/6n+L*M-
      sumSites(leaves,word.overlaps)+sumSites(leaves,word.cubic);
  },0n);
}

function cubicCancels(left,right,x,y,dimension) {
  const forms=(terms,chart)=>terms.filter(([degree])=>degree===3).map(([,word])=>
    Array.from({length:dimension},(_,i)=>sumSites(chart.map(row=>row[i+1]),word.linear)));
  const A=forms(left,x), B=forms(right,y);
  for (let i=0;i<dimension;i++) for (let j=i;j<dimension;j++) for (let k=j;k<dimension;k++) {
    const coefficient=rows=>rows.reduce((sum,row)=>sum+row[i]*row[j]*row[k],0n);
    if (coefficient(A)!==coefficient(B)) return false;
  }
  return true;
}

// Unit exponents divide twelve, and a nonunit power is zero by exponent five
// for the two prime-power rings here. Thus the values depend only on a type.
function fieldTable(modulus, point) {
  const powers = Array.from({length:4},(_,i) => point**i % modulus);
  return Array.from({length:maximum+1}, (_, e) => powers.map((q,c) => {
    const leaf = powers.reduce((sum,v,i) => i===c ? sum : sum+v,0) % modulus;
    let value = q;
    for (let j=0; j<e; j++) value = value*leaf % modulus;
    return value;
  }));
}

const fieldTables = [
  ...[2,3,4,5,6,7,8,9,10,11].map(q => fieldTable(13,q)),
  ...[2,3,4,5].map(q => fieldTable(7,q)),
  ...[2,3,4,5,6,7].map(q => fieldTable(9,q)),
  ...[2,3,4,5,6,7].map(q => fieldTable(16,q)),
];
function finiteValues(leaves) {
  return fieldTables.map((table,i) => {
    const modulus = i<10 ? 13 : i<14 ? 7 : i<20 ? 9 : 16;
    let state = table[leaves[0]];
    for (const e of leaves.slice(1)) {
      const total = state[0]+state[1]+state[2]+state[3];
      state = table[e].map((weight,c) => weight*(total-state[c]) % modulus);
    }
    return (state[0]+state[1]+state[2]+state[3]) % modulus;
  });
}

function affineData(leaves) {
  const [, , next] = leadingTerms(leaves);
  const cubic = normalizedJet(leaves).flat();
  const signed = roots.map(root => signedJet(leaves.map(BigInt),root));
  const T = leaves.reduce((sum,e) => sum+e,0);
  const affine = [BigInt(T),BigInt(next),...cubic.slice(4),...signed.flatMap(jet => jet.slice(2,4))];
  return { cubic, signed, affine };
}

function leafForms(leaves, { basis, dimension }, offset) {
  const result = leaves.map(e => {
    const form = e>=cutoff ? basis[offset++].map(x=>BigInt(period)*x) : zeros(dimension+1);
    form[0] += BigInt(e);
    return form;
  });
  return [result,offset];
}

function quadraticData(type, values) {
  return [
    varianceDifference(values,zeros(5)),
    eighth(values,eighthData(type)),
    ...roots.flatMap(root => signedJet(values,root).slice(4))
  ];
}

function directionalQuotient(poly, direction) {
  const row = zeros(direction.length+1);
  for (let i=0; i<direction.length; i++) {
    row[0] += 2n*poly[0][i+1]*direction[i];
    row[i+1] += 2n*poly[i+1][i+1]*direction[i];
    for (let j=i+1; j<direction.length; j++) {
      row[i+1] += poly[i+1][j+1]*direction[j];
      row[j+1] += poly[i+1][j+1]*direction[i];
    }
  }
  return row;
}

function rankOne(type, x, y, dimension) {
  const variable = sites(type);
  const rows = Array.from({length:dimension},(_,j) =>
    variable.map(i => (y[i][j+1]-x[i][j+1])/BigInt(period)));
  const first = rows.find(row => row.some(n => n!==0n));
  if (!first || variable.some(i => x[i][0]!==y[i][0])) return 'other';
  const divisor = first.reduce(gcd,0n);
  const direction = first.map(n => n/divisor);
  const pivot = direction.findIndex(n => n!==0n);
  if (rows.some(row => direction.some((n,i) => n*row[pivot]!==direction[pivot]*row[i])))
    return 'higherRank';
  const polys = quadraticCoefficients(params => {
    const values = type.map(BigInt);
    variable.forEach((site,i) => values[site] += BigInt(period)*params[i]);
    return quadraticData(type,values);
  },variable.length);
  const equations = polys.map(poly => directionalQuotient(poly,direction));
  const columns = Array.from({length:variable.length+1},(_,j) => equations.map(row => row[j]));
  return rationalSystem([columns[0],columns.slice(1)],[zeros(equations.length),[]])[0];
}

const treeOutcomes = {};
function refineQuadratics(left,right,x,y,dimension,remainders,extra) {
  const result=refineQuadraticChart(x,y,{
    lowerLeft:left,lowerRight:right,
    invariantDifference:(a,b)=>{
      const A=[...quadraticData(left,a),...cubicQuadraticJet(a,left,left.map(e=>e>=cutoff))];
      const B=[...quadraticData(right,b),...cubicQuadraticJet(b,right,right.map(e=>e>=cutoff))];
      const difference=A.map((v,i)=>v-B[i]);
      return extra ? [...difference,...extra(a,b)] : difference;
    },
  });
  for (const [key,value] of Object.entries(result.outcomes))
    treeOutcomes[key]=(treeOutcomes[key]??0)+value;
  for (const item of result.remainders)
    remainders.push([left,right,'quadratic',item.dimension,item.x,item.y]);
  return result.proved;
}

const buckets = new Map();
const counts = { types:0, keys:0, compared:0, integral:0, identity:0, modular:0 };
const leftover = [];
for (let a=1; a<=maximum; a++) for (let c=0; c<=maximum; c++)
  for (let e=a; e<=maximum; e++) for (let b=1; b<=maximum; b++)
    for (let d=a===e?b:1; d<=maximum; d++) {
      const leaves = [a,b,c,d,e];
      if (!qualifies(leaves)) continue;
      const [minimum,leading] = leadingTerms(leaves);
      assert.equal(minimum,6);
      const { cubic,signed,affine } = affineData(leaves);
      const q = leaves.map(BigInt);
      const key = [leading,...cubic.slice(0,4),...signed.flatMap(jet => jet.slice(0,2)),
        ...affine.map(x => mod(x,12n)),mod(eighth(q,eighthData(leaves)),6n),
        mod(varianceDifference(q,zeros(5)),12n),...finiteValues(leaves)].join();
      const bucket = buckets.get(key) ?? [];
      bucket.push({ leaves,affine });
      buckets.set(key,bucket);
      counts.types++;
    }
counts.keys = buckets.size;

for (const bucket of buckets.values()) {
  for (const item of bucket) {
    const { leaves, affine } = item;
    item.system = [affine,sites(leaves).map(site => {
      const shifted = leaves.slice();
      shifted[site] += period;
      return affineData(shifted).affine.map((x,i) => x-affine[i]);
    })];
  }
  for (let i=0; i<bucket.length; i++) for (let j=i; j<bucket.length; j++) {
    const left = bucket[i], right = bucket[j];
    counts.compared++;
    const [status,rows,count] = rationalSystem(left.system,right.system);
    if (status !== 'survived') continue;
    const lattice = integerLattice(rows,count);
    if (!lattice) continue;
    counts.integral++;
    const [x,offset] = leafForms(left.leaves,lattice,0);
    const [y] = leafForms(right.leaves,lattice,offset);
    if (equalForms(x,y)||equalForms(x,y.toReversed())) {
      counts.identity++;
      continue;
    }
    if (i===j) {
      const variable = sites(left.leaves);
      const difference = Array.from({length:lattice.dimension},(_,j) =>
        variable.map(site=>(y[site][j+1]-x[site][j+1])/BigInt(period)));
      if (variable.every(site=>x[site][0]===y[site][0]) &&
          unitLiftingPrime(left.leaves,variable,period,difference)) {
        counts.lifted = (counts.lifted??0)+1;
        continue;
      }
      const outcome = rankOne(left.leaves,x,y,lattice.dimension);
      counts[outcome] = (counts[outcome]??0)+1;
      if (!['inconsistent','negative','noninteger'].includes(outcome))
        refineQuadratics(left.leaves,right.leaves,x,y,lattice.dimension,leftover);
    } else {
      if (affinePairUnitLiftingPrime(left.leaves,x,y) ||
          affinePairUnitLiftingPrime(left.leaves,x,y.toReversed())) {
        counts.crossLifted = (counts.crossLifted??0)+1;
        continue;
      }
      const polys = quadraticCoefficients(params => {
        const a = quadraticData(left.leaves,x.map(form => evaluate(form,params)));
        const b = quadraticData(right.leaves,y.map(form => evaluate(form,params)));
        return a.map((value,k) => value-b[k]);
      },lattice.dimension);
      if (moduli.some(m => !permitsResidue(polys,m,lattice.dimension))) counts.modular++;
      else refineQuadratics(left.leaves,right.leaves,x,y,lattice.dimension,leftover);
    }
  }
}

const firstTreeOutcomes = { ...treeOutcomes };
const secondRemainder = [];
let lowNinth=0, cubicFifth=0;
for (const [left,right,,dimension,x,y] of leftover) {
  const A=ninthData(left), B=ninthData(right);
  const hasNinth=A&&B&&cubicCancels(A,B,x,y,dimension);
  const hasFifth=![...left,...right].includes(5);
  if (hasNinth) lowNinth++;
  if (hasFifth) cubicFifth++;
  if (!hasNinth&&!hasFifth) {
    secondRemainder.push([left,right,'quadratic',dimension,x,y]);
    continue;
  }
  refineQuadratics(left,right,x,y,dimension,secondRemainder,(a,b)=>{
    const out=[];
    if (hasNinth) out.push(ninth(a,A)-ninth(b,B));
    if (hasFifth) {
      const A=cubicQuadraticJet(a,left,left.map(e=>e>=cutoff),5);
      const B=cubicQuadraticJet(b,right,right.map(e=>e>=cutoff),5);
      out.push(...A.map((v,i)=>v-B[i]));
    }
    return out;
  });
}
const centralZeroType = leaves =>
  leaves[2]===0 && leaves[0]>=7 && leaves[4]>=7 && leaves[1]>=6 && leaves[3]>=6;
assert.equal(secondRemainder.length,4);
assert(secondRemainder.every(([left,right])=>centralZeroType(left)&&centralZeroType(right)));

const choose2 = n => n*(n-1n)/2n;
const choose3 = n => n*(n-1n)*(n-2n)/6n;
function centeredZeroCheck(leaves) {
  assert(centralZeroType(leaves));
  const [a,b,,d,e]=leaves.map(BigInt);
  const T=a+b+d+e, A=a+e, B=b+d;
  const P=a+b, Q=d+e, U=(a-b)**2n, W=(e-d)**2n, C=U+W;
  const p=specialization(leaves.map(value=>value+1));
  assert.equal(2n*p[8],T*T+C+10n*T+2n*B+30n);
  const g2=(T*T+C)/2n+T+12n;
  const g3Times12=96n+56n*T-6n*T*T+T**3n+(3n*T-6n)*C;
  assert.equal(12n*p[9],g3Times12+12n*(T*(2n*T+12n)+choose2(B)+2n*T+13n));
  const g4Times192=768n-1184n*T+472n*T*T-40n*T**3n+2n*T**4n-192n*P*Q+
    (88n-120n*T+12n*T*T)*C+2n*C*C+8n*U*W;
  const positive=choose3(B)+choose2(B)+B+choose2(T)+10n*T+14n;
  assert.equal(192n*p[10],g4Times192+192n*(positive+T*g2+T*(2n*T+8n)+4n*choose2(T)));
  const X=a-e, Y=b-d;
  const m=A-6n, n=B-6n;
  const variance=41n*m*m+45n*n*n-30n*m*n-54n*m+162n*n+729n+
    40n*X*X+36n*Y*Y-24n*X*Y;
  assert.equal(variance,varianceDifference(leaves.map(BigInt),zeros(5))+2097n);
}
let centralChecks=0;
for (const a of [7,8,12,23]) for (const b of [6,9,14]) for (const d of [6,12,18])
  for (const e of [7,8,12,21]) {
    centeredZeroCheck([a,b,0,d,e]);
    centralChecks++;
  }

let coefficientChecks=0;
let cubicChecks=0;
function checkCubicOrders(leaves, polynomial) {
  const order=5, z=[0n,0n], one=[1n,0n];
  const E=(a,b)=>[a[0]+b[0],a[1]+b[1]];
  const M=([a,b],[c,d])=>[a*c-b*d,a*d+b*c-b*d];
  const K=c=>[c,...Array(order).fill(z)];
  const q=[[0n,1n],[1n,-1n],...Array(order-1).fill(z)];
  const product=(a,b)=>a.map((_,i)=>a.slice(0,i+1).reduce(
    (sum,c,j)=>E(sum,M(c,b[i-j])),z));
  const q2=product(q,q), q3=product(q,q2);
  const G=q2.map((c,i)=>E(E(c,q3[i]),i===0 ? one : z));
  const GPower=leaves.reduce((state,e)=>{
    for (let i=0;i<e;i++) state=product(state,G);
    return state;
  },K(one));
  const source=polynomial.reduceRight((state,c)=>{
    const next=product(state,q);
    next[0]=E(next[0],[c,0n]);
    return next;
  },K(z));
  const fixedThenVariable=leaves.map(e=>e>=6);
  const values=leaves.map(BigInt);
  const normalized=[...normalizedJet(leaves),
    cubicQuadraticJet(values,leaves,fixedThenVariable,4),
    cubicQuadraticJet(values,leaves,fixedThenVariable,5)];
  assert.deepEqual(product(normalized,GPower),source);
}
for (const type of [[1,1,2,2,5],[4,1,7,13,16],[8,12,0,7,12],[7,12,0,12,12]]) {
  for (const bump of [0,12,24]) {
    const leaves=type.map((e,i)=>e>=cutoff&&i%2===0 ? e+bump : e);
    const p=specialization(leaves.map(e=>e+1));
    const [minimum,first,next]=leadingTerms(leaves);
    assert.equal(minimum,6);
    assert.deepEqual(p.slice(6,8),[BigInt(first),BigInt(next)]);
    assert.equal(p[8],eighth(leaves.map(BigInt),eighthData(type)));
    const terms=ninthData(type);
    if (terms) assert.equal(p[9],ninth(leaves.map(BigInt),terms));
    checkCubicOrders(leaves,p);
    cubicChecks++;
    coefficientChecks++;
  }
}

function evaluateAtInteger(leaves,q,modulus) {
  const colors=Array.from({length:4},(_,c)=>q**BigInt(c));
  const factors=colors.map((_,c)=>colors.reduce((sum,x,i)=>c===i ? sum : sum+x,0n));
  let state;
  for (const e of leaves) {
    const weights=colors.map((value,c)=>value*factors[c]**BigInt(e)%modulus);
    if (!state) state=weights;
    else {
      const total=state.reduce((s,v)=>s+v,0n);
      state=weights.map((weight,i)=>weight*(total-state[i])%modulus);
    }
  }
  return state.reduce((s,v)=>s+v,0n)%modulus;
}
let liftChecks=0;
for (const type of [[1,1,2,2,5],[4,1,7,13,16],[8,12,0,7,12]]) for (const prime of [5,7,13]) {
  const p=BigInt(prime);
  const points=Array.from({length:prime-1},(_,i)=>i+1).flatMap(q=>[q,q+prime])
    .map(BigInt).filter(q=>{
      const powers=Array.from({length:4},(_,i)=>q**BigInt(i));
      const total=powers.reduce((s,v)=>s+v,0n);
      return powers.every(v=>(total-v)**12n%p===1n);
    });
  const rows=unitLiftRows(type,12,prime);
  assert.equal(rows.length,points.length);
  for (const [i,q] of points.entries()) for (const depth of [0,1,2]) {
    const divisor=p**BigInt(depth+1), modulus=p*divisor, step=12*prime**depth;
    const left=type.with(2,type[2]+step);
    const right=left.with(2,left[2]-step).with(4,left[4]+2*step);
    const difference=mod(evaluateAtInteger(right,q,modulus)-evaluateAtInteger(left,q,modulus),modulus);
    assert.equal(difference%divisor,0n);
    assert.equal(difference/divisor,BigInt(mod(2*rows[i][4]-rows[i][2],prime)));
    liftChecks++;
  }
}

assert.deepEqual(counts,{types:95400,keys:77321,compared:117954,integral:101126,identity:68364,
  modular:2,survived:252,crossLifted:5652,lifted:26520,negative:78,higherRank:186});
assert.equal(leftover.length,41);
console.log({...counts,firstTreeOutcomes,firstRemainder:leftover.length});
console.log({ninthAvailable:lowNinth,fifthAvailable:cubicFifth,treeOutcomes,
  centralZeroCharts:secondRemainder.length,centralChecks,coefficientChecks,cubicChecks,liftChecks});
