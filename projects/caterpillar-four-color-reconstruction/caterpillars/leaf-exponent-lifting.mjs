import assert from 'node:assert/strict';
import { integerLattice, rationalSystem } from './check-four-long-spine.mjs';
import { addEquation, substitute } from './verify-seven-mark-energy.mjs';

const mod = (x,p) => ((x%p)+p)%p;
const powers = new Map();
function liftPoints(period, prime) {
  const key = period+','+prime;
  if (powers.has(key)) return powers.get(key);
  const p = BigInt(prime);
  const points = [];
  for (let base=1; base<prime; base++) for (const q of [base,base+prime]) {
    const power = Array.from({length:4},(_,i)=>BigInt(q)**BigInt(i));
    const leaf = power.map((_,color) => power.reduce((s,v,c) => c===color ? s : s+v,0n));
    const unit = leaf.map(x=>x**BigInt(period));
    if (unit.some(x=>x%p!==1n)) continue;
    points.push({
      colors: power.map(x=>Number(x%p)),
      leaves: leaf.map(x=>Number(x%p)),
      logarithms: unit.map(x=>Number((x-1n)/p%p)),
    });
  }
  powers.set(key,points);
  return points;
}

function modularPower(x,n,p) {
  let out = 1;
  while (n>0) {
    if (n%2) out = out*x%p;
    n = Math.floor(n/2);
    x = x*x%p;
  }
  return out;
}

function partials(load, prime) {
  const prefix = [load[0]];
  for (let i=1;i<load.length;i++) {
    const previous = prefix[i-1];
    const sum = previous.reduce((a,b)=>a+b,0);
    prefix.push(load[i].map((value,c)=>value*(sum-previous[c])%prime));
  }
  return prefix;
}

// The i-th entry is the first p-adic coefficient of increasing exponent i
// by one period while fixing the other exponents, computed modulo prime.
export function unitLiftRows(leaves, period, prime) {
  return liftPoints(period,prime).map(({colors,leaves:factor,logarithms}) => {
    const load = leaves.map(e=>colors.map((weight,c)=>weight*modularPower(factor[c],e,prime)%prime));
    const left = partials(load,prime);
    const right = partials(load.toReversed(),prime).toReversed();
    return load.map((_,i) => {
      const suffix = right[i+1];
      const tail = suffix?.reduce((a,b)=>a+b,0) ?? 0;
      return left[i].reduce((sum,value,c)=>
        (sum+value*(suffix ? tail-suffix[c] : 1)*logarithms[c])%prime,0);
    });
  });
}

function modularRank(input, columnCount, prime) {
  const rows = input.map(row=>row.slice());
  let rank = 0;
  for (let col=0;col<columnCount;col++) {
    const pivot = rows.findIndex((row,i)=>i>=rank && row[col]!==0);
    if (pivot===-1) continue;
    [rows[rank],rows[pivot]] = [rows[pivot],rows[rank]];
    const scale = modularPower(rows[rank][col],prime-2,prime);
    for (let i=rank+1;i<rows.length;i++) {
      const coefficient = rows[i][col]*scale%prime;
      if (coefficient===0) continue;
      for (let j=col;j<columnCount;j++) rows[i][j]=mod(rows[i][j]-coefficient*rows[rank][j],prime);
    }
    rank++;
  }
  return rank;
}

// Columns generate the lattice of integral quotient differences in site order.
// A saturated lattice containing those differences is also sufficient.
export function unitLiftingPrime(leaves, sites, period, columns,
  primes = [13,7,5,19,31,37,61]) {
  for (const prime of primes) {
    assert(prime>2);
    const p = BigInt(prime);
    const reduced = columns.map(col=>col.map(x=>Number(mod(x,p))));
    const differenceRank = modularRank(reduced,sites.length,prime);
    const rows = unitLiftRows(leaves,period,prime);
    const projected = rows.map(row=>reduced.map(col=>
      sites.reduce((sum,site,i)=>(sum+row[site]*col[i])%prime,0)));
    if (modularRank(projected,columns.length,prime)===differenceRank) return prime;
  }
  return undefined;
}

// The j-th slopes array lists increments of exact affine statistics as
// quotient j increases by one. A prime certifies equality within the type.
export function affineUnitLiftingPrime(leaves, sites, period, slopes, primes) {
  if (sites.length===0) return undefined;
  const values = Array(slopes[0].length).fill(0n);
  const [result,rows,count] = rationalSystem([values,slopes],[values,[]]);
  assert.equal(result,'survived');
  const { basis,dimension } = integerLattice(rows,count);
  const columns = Array.from({length:dimension},(_,i)=>basis.map(row=>row[i+1]));
  return unitLiftingPrime(leaves,sites,period,columns,primes);
}

function homogeneousKernel(columns, dimension) {
  let rows = [];
  for (const column of columns) {
    const equation = [0n,...column];
    if (substitute(rows,equation,1n).exponent.every(x=>x===0n)) continue;
    rows = addEquation(rows,equation);
    assert(rows);
  }
  const lattice = integerLattice(rows,dimension);
  assert(lattice);
  return Array.from({length:lattice.dimension},(_,i)=>lattice.basis.map(row=>row[i+1]));
}

// The two arrays represent the candidate leaf counts as integer affine forms
// in the same signed lattice parameters. Test whether all same-polynomial
// candidates must have identical counts in this orientation.
export function affinePairUnitLiftingPrime(leaves, left, right, primes) {
  const columns = Array.from({length:left[0].length},(_,j)=>
    left.map((row,i)=>right[i][j]-row[j]));
  const sites = leaves.map((_,i)=>i);
  const saturated = homogeneousKernel(homogeneousKernel(columns,sites.length),sites.length);
  for (const step of [12,6,4,3,2]) {
    const modulus=BigInt(step);
    if (columns.some(col=>col.some(x=>x%modulus!==0n))) continue;
    if (left.some((row,i)=>(row[0]-BigInt(leaves[i]))%modulus!==0n||
        row.slice(1).some(x=>x%modulus!==0n))) continue;
    const p = unitLiftingPrime(leaves,sites,step,saturated,primes);
    if (p) return p;
  }
  return undefined;
}
