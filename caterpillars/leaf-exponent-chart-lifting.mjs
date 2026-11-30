import assert from 'node:assert/strict';
import { unitLiftRows } from './leaf-exponent-lifting.mjs';

const residue = (n,p) => (n%p+p)%p;
const rowValue = (row,point) => point.reduce((sum,n,i) => sum+n*row[i+1],row[0]);
function power(base,exponent,modulus) {
  let result = 1n;
  while (exponent>0n) {
    if (exponent%2n===1n) result = result*base%modulus;
    base = base*base%modulus;
    exponent/=2n;
  }
  return result;
}

const evaluationPoints = new Map();
function points(prime,period,lifts,allowNonunits=false) {
  const key = [prime,period,lifts,allowNonunits].join(',');
  if (evaluationPoints.has(key)) return evaluationPoints.get(key);
  const result = [];
  for (let present=1;present<prime;present++) for (let j=0;j<lifts;j++) {
    const q = BigInt(present+j*prime);
    const colors = Array.from({length:4},(_,i) => q**BigInt(i));
    const total = colors.reduce((a,b) => a+b,0n);
    const factors = colors.map(color => total-color);
    const p=BigInt(prime);
    if (factors.some(v => (!allowNonunits||v%p!==0n) && power(v,BigInt(period),p)!==1n)) continue;
    result.push({colors,factors,cached:new Map()});
  }
  evaluationPoints.set(key,result);
  return result;
}

function atPoint(leaves,point,modulus,prime,variable=null) {
  let cache = point.cached.get(modulus);
  if (!cache) {
    cache=point.factors.map(() => new Map());
    point.cached.set(modulus,cache);
  }
  const groupOrder = modulus/prime*(prime-1n);
  let state;
  for (const [i,exponent] of leaves.entries()) {
    const sum = state?.reduce((a,b) => a+b,0n) ?? 0n;
    state = point.factors.map((base,c) => {
      if (base%prime===0n && variable?.[i]) return 0n;
      const reduced = base%prime===0n ? exponent : residue(exponent,groupOrder);
      let local = cache[c].get(reduced);
      if (local===undefined) {
        local=point.colors[c]*power(base,reduced,modulus)%modulus;
        cache[c].set(reduced,local);
      }
      return local*(state ? sum-state[c] : 1n)%modulus;
    });
  }
  return state.reduce((a,b) => a+b,0n)%modulus;
}

function inverse(a,p) {
  for (let x=1;x<p;x++) if (a*x%p===1) return x;
  throw new Error('Prime field pivot has no inverse');
}

// Return a particular solution and the free column indices of a linear system.
function fieldElimination(rows,rhs,dimension,prime) {
  const matrix = rows.map((row,i) => [...row,rhs[i]]);
  const pivots = [];
  for (let col=0;col<dimension;col++) {
    const r = matrix.findIndex((row,i) => i>=pivots.length && row[col]!==0);
    if (r<0) continue;
    const pivot = pivots.length;
    [matrix[r],matrix[pivot]]=[matrix[pivot],matrix[r]];
    const scale = inverse(matrix[pivot][col],prime);
    matrix[pivot] = matrix[pivot].map(n => n*scale%prime);
    for (const [i,row] of matrix.entries()) {
      const multiplier = row[col];
      if (i===pivot || multiplier===0) continue;
      matrix[i]=row.map((n,j) => residue(n-multiplier*matrix[pivot][j],prime));
    }
    pivots.push(col);
  }
  if (matrix.slice(pivots.length).some(row => row[dimension]!==0)) return null;
  const free = Array.from({length:dimension},(_,i) => i).filter(i => !pivots.includes(i));
  return {matrix,pivots,free};
}

function fieldSolutions(system,dimension,prime) {
  const {matrix,pivots,free} = system;
  const out = [];
  for (let index=0;index<prime**free.length;index++) {
    let quotient = index;
    const point = Array(dimension).fill(0);
    for (const i of free) {
      point[i]=quotient%prime;
      quotient=Math.floor(quotient/prime);
    }
    for (const [r,i] of pivots.entries()) {
      point[i]=residue(free.reduce((n,j) => n-matrix[r][j]*point[j],matrix[r][dimension]),prime);
    }
    out.push(point.map(BigInt));
  }
  return out;
}

function quadratic(poly,params) {
  const point = [1n,...params];
  return poly.reduce((total,row,i) => total+row.reduce((s,k,j) => s+k*point[i]*point[j],0n),0n);
}

function gradient(poly,params,p) {
  return params.map((_,k) => {
    const j = k+1;
    let slope = poly[0][j]+2n*poly[j][j]*params[k];
    for (let i=1;i<j;i++) slope+=poly[i][j]*params[i-1];
    for (let i=j+1;i<poly.length;i++) slope+=poly[j][i]*params[i-1];
    return Number(residue(slope,p));
  });
}

// The affine equation on x+y obtained by dividing Q(y)-Q(x) by a
// nonzero scalar in the difference y-x, and clearing the factor two.
export function polarMeanRow(poly,direction) {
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

// Same-type case. For a nonzero difference, divide out its common prime
// power. Enumerate the possible normalized projective directions modulo p.
export function directionalLiftingObstruction(leaves,sites,period,affineSlopes,quadratics,
  primes=[13,7,5,19,31,37,61]) {
  const dimension=sites.length;
  for (const prime of primes) {
    const p=BigInt(prime);
    const slopes=affineSlopes[0].map((_,j) => affineSlopes.map(col => Number(residue(col[j],p))));
    const unitDirections=unitLiftRows(leaves,period,prime).map(row => sites.map(i => row[i]));
    const all=[...slopes,...unitDirections];
    const kernel=fieldElimination(all,Array(all.length).fill(0),dimension,prime);
    assert(kernel);
    if (kernel.free.length===0) return prime;
    if (prime**kernel.free.length>4000) continue;
    const test = fieldSolutions(kernel,dimension,prime)
      .filter(v => v.find(n => n!==0n)===1n);
    if (test.every(direction => {
      const rows = quadratics.map(Q => polarMeanRow(Q,direction));
      return fieldElimination(rows.map(row => row.slice(1).map(n => Number(residue(n,p)))),
        rows.map(row=>Number(residue(-row[0],p))),dimension,prime)===null;
    })) return prime;
  }
  return undefined;
}

// Both boards give affine leaf counts in a common saturated chart. Rows contain
// the constant followed by coefficients divisible by period. Any genuine match
// obeys both the evaluation differences and the optional primitive quadratics.
// The initial unit-power precision can exceed one when every unit L satisfies
// L^period = 1 mod p^initialPrecision. Nonunit variable terms are omitted only
// when a physical lower bound proves that they vanish to the maximum precision.
export function chartLiftingObstruction(left,right,period,polynomials = [],
  {primes=[13,7,5],depth=3,branchBudget=520,lifts=2,nonunitLower,initialPrecision=1} = {}) {
  const dimension = left[0].length-1;
  const step = BigInt(period);
  assert([...left,...right].every(row => row.length===dimension+1 && row.slice(1).every(c => c%step===0n)));
  const variable = nonunitLower ? [left,right].map((forms,j)=>forms.map((row,i)=>{
    const varies=row.slice(1).some(c=>c!==0n);
    if (varies) assert(nonunitLower[j][i]>=depth+initialPrecision);
    else assert(row[0]>=0n);
    return varies;
  })) : [];
  for (const prime of primes) {
    const p = BigInt(prime), ps = points(prime,period,lifts,Boolean(nonunitLower));
    if (ps.length===0) continue;
    const initial=p**BigInt(initialPrecision);
    assert(initialPrecision===1||ps.every(point=>point.factors.every(f=>
      f%p===0n||power(f,step,initial)===1n)));
    const zero = Array(dimension).fill(0n);
    function differences(parameters,modulus) {
      const X = left.map(row => rowValue(row,parameters)), Y = right.map(row => rowValue(row,parameters));
      return ps.map(point => residue(
        atPoint(X,point,modulus,p,variable[0])-atPoint(Y,point,modulus,p,variable[1]),modulus));
    }
    const base = differences(zero,p*initial);
    if (base.some(n => n%initial!==0n)) return {prime,depth:initialPrecision};
    const columns = Array.from({length:dimension},(_,j) => {
      const unit = zero.with(j,1n);
      return differences(unit,p*initial).map((n,i) => {
        const d = residue(n-base[i],p*initial);
        assert.equal(d%initial,0n);
        return Number(d/initial);
      });
    });
    const derivatives = base.map((_,i) => columns.map(column => column[i]));
    let candidates=[zero], digitWeight=1n;
    for (let level=0;level<depth;level++) {
      const targetWeight=initial*digitWeight, modulus=p*targetWeight;
      const next=[];
      let overBudget=false;
      for (const point of candidates) {
        const f = differences(point,modulus);
        assert(f.every(n => n%targetWeight===0n));
        const rhs = f.map(n => Number(residue(-n/targetWeight,p)));
        const rows = derivatives.slice();
        if (level>0) for (const poly of polynomials) {
          const q = quadratic(poly,point);
          assert.equal(q%digitWeight,0n);
          rows.push(gradient(poly,point,p));
          rhs.push(Number(residue(-q/digitWeight,p)));
        }
        const system = fieldElimination(rows,rhs,dimension,prime);
        if (!system) continue;
        if (next.length+prime**system.free.length>branchBudget) {
          overBudget=true;
          break;
        }
        for (const digits of fieldSolutions(system,dimension,prime)) {
          const nextPoint=point.map((n,i) => n+digitWeight*digits[i]);
          if (level===0 && polynomials.some(poly => quadratic(poly,nextPoint)%p!==0n)) continue;
          next.push(nextPoint);
        }
      }
      if (overBudget) break; // An incomplete branch carries no certificate.
      if (next.length===0) return {prime,depth:level+1+initialPrecision};
      candidates=next;
      digitWeight*=p;
    }
  }
  return undefined;
}
