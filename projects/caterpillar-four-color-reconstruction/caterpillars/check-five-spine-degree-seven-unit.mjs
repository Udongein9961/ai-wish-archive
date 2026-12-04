import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import { evaluate, fieldValues, integerLattice, moduli, normalizedJet, permitsResidue,
  quadraticCoefficients, rationalSystem, roots, signedJet, varianceDifference } from './check-four-long-spine.mjs';
import { gcd } from './verify-seven-mark-energy.mjs';
import { fourthCubicTerms, fourthCubicValue, verifyFourthCubic } from './five-spine-fourth-cubic-coefficient.mjs';
import { affinePairUnitLiftingPrime, affineUnitLiftingPrime } from './leaf-exponent-lifting.mjs';
import { chartLiftingObstruction } from './leaf-exponent-chart-lifting.mjs';
import { refineQuadraticChart } from './quadratic-affine-refinement.mjs';
import { cubicQuadraticJet } from './cubic-quadratic-jet.mjs';

const cutoff = 6, period = 12;
const words = [[0],[1],[2],[3]];
for (let length=1;length<5;length++) {
  const previous = words.splice(0);
  for (const word of previous) for (let c=0;c<4;c++) if (c!==word.at(-1)) words.push([...word,c]);
}

function incrementsFor(type,degree) {
  return words.flatMap(word => {
    const minimum = word.reduce((sum,color,i) => sum+(color===0 ? type[i] : color),0);
    return minimum<=degree ? [{word,offset:degree-minimum}] : [];
  });
}

function lowCoefficient(data,leaves) {
  let result = 0n;
  for (const {word,offset} of data) {
    const loads = [0n,0n,0n,0n];
    word.forEach((c,i) => { loads[c] += leaves[i]; });
    const linear = loads[0]+loads[2]+loads[3];
    if (offset===0) result++;
    else if (offset===1) result+=linear;
    else if (offset===2) result+=linear*(linear-1n)/2n+loads[0]+loads[1]+loads[3];
    else if (offset===3) {
      // The common cubic binomial from the sole weight-seven word is separate.
      result+=linear*(loads[0]+loads[1]+loads[3])-(loads[0]+loads[3])+loads[1]+loads[2];
    } else throw new Error('Coefficient requires more than three increments');
  }
  return result;
}

function reverseCanonical(leaves) {
  const back = leaves.toReversed();
  return (leaves.find((n,i) => n!==back[i]) ?? 0) <= (back.find((n,i) => n!==leaves[i]) ?? 0);
}

function cubicSignedData(leaves) {
  return [normalizedJet(leaves).flat(),roots.map(root => signedJet(leaves.map(BigInt),root))];
}
function eighthCoefficient(leaves) {
  const [a,b0,c,d,e] = leaves;
  const contribution = [
    0,2,4,8,2,5,8,14
  ][Number(a===2)+2*Number(c===2)+4*Number(e===2)];
  return b0+d+3+Number(b0===3)+Number(d===3)+contribution;
}
function statistics(leaves,jet,signed) {
  const T = leaves.reduce((sum,n) => sum+n,0);
  return [BigInt(T),BigInt(eighthCoefficient(leaves)),...jet.slice(4),...signed.flatMap(v => v.slice(2,4))];
}
function modThirteen(leaves) {
  const modulus = 13;
  return [2,3,4,5].map(q => {
    const colors = [0,1,2,3].map(c => q**c%modulus);
    const total = colors.reduce((a,b) => a+b,0);
    let state;
    for (const n of leaves) {
      const current = state?.reduce((a,b) => a+b,0) ?? 0;
      state = colors.map((v,c) => {
        const exponent = n===0 ? 0 : 1+(n-1)%12;
        let factor = 1;
        for (let k=0;k<exponent;k++) factor = factor*((total-v)%modulus)%modulus;
        return v*factor*(state ? current-state[c] : 1)%modulus;
      });
    }
    return state.reduce((a,b) => a+b,0)%modulus;
  });
}
function data(leaves) {
  const [jet,signed] = cubicSignedData(leaves);
  const affine = statistics(leaves,jet,signed);
  const ninthWords = incrementsFor(leaves,9);
  const tenthWords = incrementsFor(leaves,10);
  const ninth = lowCoefficient(ninthWords,leaves.map(BigInt));
  const key = [affine[0]%BigInt(period),affine[1]%BigInt(period),ninth%6n,...jet.slice(0,4),
    ...signed.flatMap(v => v.slice(0,2)),...fieldValues(leaves),...modThirteen(leaves)].join(',');
  return { leaves,key,affine,ninthWords,tenthWords,variable:leaves.map(n => n>=cutoff) };
}

function differenceColumn(leaves,i,base) {
  const shifted = leaves.with(i,leaves[i]+period);
  return statistics(shifted,...cubicSignedData(shifted)).map((v,j) => v-base[j]);
}

function forms(type,basis,index,dimension) {
  const result = type.leaves.map(n => {
    const row = n<cutoff ? Array(dimension+1).fill(0n) : basis[index++].map(t => BigInt(period)*t);
    row[0]+=BigInt(n);
    return row;
  });
  return [result,index];
}

const same = (a,b) => a.every((row,i) => row.every((n,j) => n===b[i][j]));
function quadraticValues(type,point) {
  type.fourthTerms ??= fourthCubicTerms(type.leaves);
  return [varianceDifference(point,Array(5).fill(0n)),lowCoefficient(type.ninthWords,point),
    lowCoefficient(type.tenthWords,point),
    ...fourthCubicValue(type.fourthTerms,point),
    ...roots.flatMap(root => signedJet(point,root).slice(4))];
}

const chooseThree = n => n*(n-1n)*(n-2n)/6n;
function invariantsDifference(left,right,x,y,extended=false) {
  const A = quadraticValues(left,x), B = quadraticValues(right,y);
  const diff = A.map((v,j) => v-B[j]);
  diff[2]+=chooseThree(x[1]+x[3])-chooseThree(y[1]+y[3]);
  if (extended) {
    const f = cubicQuadraticJet(x,left.leaves,left.variable,5);
    const g = cubicQuadraticJet(y,right.leaves,right.variable,5);
    diff.push(...f.map((v,j) => v-g[j]));
  }
  return diff;
}
function quadraticDifference(left,right,x,y,dimension) {
  return quadraticCoefficients(params => invariantsDifference(left,right,
    x.map(f => evaluate(f,params)),y.map(f => evaluate(f,params))),dimension);
}

function directionalEquation(poly,direction) {
  const row = Array(direction.length+1).fill(0n);
  for (let i=0;i<direction.length;i++) {
    row[0]+=2n*poly[0][i+1]*direction[i];
    row[i+1]+=2n*poly[i+1][i+1]*direction[i];
    for (let j=i+1;j<direction.length;j++) {
      row[i+1]+=poly[i+1][j+1]*direction[j];
      row[j+1]+=poly[i+1][j+1]*direction[i];
    }
  }
  return row;
}

function sameType(left,x,y,dimension) {
  const sites = left.leaves.flatMap((n,i) => n>=cutoff ? [i] : []);
  const step = BigInt(period);
  assert(sites.every(i => x[i][0]===y[i][0]));
  const directions = Array.from({length:dimension},(_,j) => sites.map(i => (y[i][j+1]-x[i][j+1])/step));
  const first = directions.find(d => d.some(n => n!==0n));
  assert(first);
  const div = first.reduce(gcd,0n), direction = first.map(n => n/div);
  const pivot = direction.findIndex(n => n!==0n);
  if (!directions.every(col => direction.every((n,i) => n*col[pivot]===direction[pivot]*col[i]))) return 'rankTwo';

  const polynomials = quadraticCoefficients(params => {
    const point = left.leaves.map(BigInt);
    sites.forEach((pos,i) => { point[pos]+=step*params[i]; });
    return quadraticValues(left,point);
  },sites.length);
  const rows = polynomials.map(p => directionalEquation(p,direction));
  const columns = Array.from({length:sites.length+1},(_,i) => rows.map(row => row[i]));
  const [status] = rationalSystem([columns[0],columns.slice(1)],[Array(rows.length).fill(0n),[]]);
  return status;
}

const buckets = new Map();
const max = cutoff+period-1;
let representatives = 0;
for (let a=2;a<=max;a++) for (let c=2;c<=max;c++) for (let e=2;e<=max;e++) {
  if (Math.min(a,c,e)!==2) continue;
  for (let b0=3;b0<=max;b0++) for (let d=3;d<=max;d++) {
    const leaves = [a,b0,c,d,e];
    if (!reverseCanonical(leaves)) continue;
    const type = data(leaves);
    const bucket = buckets.get(type.key) ?? [];
    bucket.push(type);
    buckets.set(type.key,bucket);
    representatives++;
  }
}
const stats = {representatives,keys:buckets.size,compared:0,rational:0,integer:0,hypothesesAlreadyEqual:0,
  modular:0,directionalInconsistent:0,directionalNegative:0,directionalNoninteger:0,lifted:0,
  prior:0,pairLifting:0,chartLifting:0,quadraticRefinement:0};
const remaining = [];
const refinementOutcomes = {};
for (const bucket of buckets.values()) {
  for (let i=0;i<bucket.length;i++) for (let j=i;j<bucket.length;j++) {
    const left = bucket[i], right = bucket[j];
    stats.compared++;
    for (const t of [left,right]) t.system ??= [t.affine,t.leaves.flatMap((n,k) => n<cutoff ? [] :
      [differenceColumn(t.leaves,k,t.affine)])];
    const [status,rows,count] = rationalSystem(left.system,right.system);
    if (status!=='survived') continue;
    stats.rational++;
    const chart = integerLattice(rows,count);
    if (!chart) continue;
    stats.integer++;
    const {basis,dimension} = chart;
    const [x,offset] = forms(left,basis,0,dimension);
    const [y] = forms(right,basis,offset,dimension);
    if (same(x,y) || same(x,y.toReversed())) {
      stats.hypothesesAlreadyEqual++;
      continue;
    }
    const bothEnds = t => t.leaves[0]===2 && t.leaves[4]===2;
    const triple = t => bothEnds(t) && t.leaves[2]===2;
    if (triple(left) || triple(right) || (bothEnds(left) && bothEnds(right))) {
      stats.prior++;
      continue;
    }
    if (i===j) {
      const directional = sameType(left,x,y,dimension);
      if (directional==='inconsistent') { stats.directionalInconsistent++; continue; }
      if (directional==='negative') { stats.directionalNegative++; continue; }
      if (directional==='noninteger') { stats.directionalNoninteger++; continue; }
      const sites = left.leaves.flatMap((n,k) => n>=cutoff ? [k] : []);
      if (affineUnitLiftingPrime(left.leaves,sites,period,left.system[1])) { stats.lifted++; continue; }
    } else {
      const p = quadraticDifference(left,right,x,y,dimension);
      if (moduli.some(m => (dimension<=5 || m<=5) && !permitsResidue(p,m,dimension))) {
        stats.modular++;
        continue;
      }
      if (affinePairUnitLiftingPrime(left.leaves,x,y) ||
          affinePairUnitLiftingPrime(left.leaves,x,y.toReversed())) { stats.pairLifting++; continue; }
      if (chartLiftingObstruction(x,y,period,p)) { stats.chartLifting++; continue; }
    }
    const result = refineQuadraticChart(x,y,{
      lowerLeft:left.leaves,lowerRight:right.leaves,
      invariantDifference:(a,b) => invariantsDifference(left,right,a,b,true),
      extraObstruction:(a,b,p) => Boolean(affinePairUnitLiftingPrime(left.leaves,a,b) ||
        affinePairUnitLiftingPrime(left.leaves,a,b.toReversed()) || chartLiftingObstruction(a,b,period,p))
    });
    for (const [key,number] of Object.entries(result.outcomes)) {
      refinementOutcomes[key]=(refinementOutcomes[key]??0)+number;
    }
    if (result.proved) stats.quadraticRefinement++;
    else for (const h of result.remainders) remaining.push({left:left.leaves,right:right.leaves,...h});
  }
}

let independent = 0;
for (let k=0;k<90;k++) {
  const leaves = [2+(k%9),3+k%11,2+((k*k+3)%7),3+(k*7%13),2+(k*11%17)];
  leaves[2*(k%3)] = 2;
  const output = specialization(leaves.map(n => n+1));
  const t = data(leaves);
  assert.equal(output[8],t.affine[1]);
  assert.equal(output[9],lowCoefficient(t.ninthWords,leaves.map(BigInt)));
  assert.equal(output[10],lowCoefficient(t.tenthWords,leaves.map(BigInt))+chooseThree(BigInt(leaves[1]+leaves[3])));
  assert.deepEqual(modThirteen(leaves),[2n,3n,4n,5n].map(q => Number(
    output.reduceRight((acc,p) => (q*acc+p)%13n,0n))));
  verifyFourthCubic(leaves,output);
  independent++;
}
console.log({...stats,refinementOutcomes,remaining:remaining.length,independent});
if (remaining.length) {
  const by = new Map();
  const tags = t => [t[0]===2,t[2]===2,t[4]===2].map(n => Number(n)).join('');
  for (const {left,right,dimension} of remaining) {
    const key = [tags(left),tags(right),dimension,left===right ? 'same' : 'different'].join(',');
    by.set(key,(by.get(key)??0)+1);
  }
  console.log(Object.fromEntries(by));
  console.dir(remaining.slice(0,6),{depth:6});
}
assert.equal(remaining.length,0);
