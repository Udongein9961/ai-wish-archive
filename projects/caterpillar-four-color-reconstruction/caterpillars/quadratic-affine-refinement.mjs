import assert from 'node:assert/strict';
import { evaluate, integerLattice, moduli, permitsResidue, quadraticCoefficients } from './check-four-long-spine.mjs';
import { equalForms } from './check-five-spine-low-degree.mjs';
import { addEquation, primitive, substitute } from './verify-seven-mark-energy.mjs';

const zeros = n => Array(n).fill(0n);

function latticeWithEquations(equations, dimension) {
  let rows = [];
  for (const form of equations) {
    if (substitute(rows,form,1n).exponent.every(c=>c===0n)) continue;
    rows=addEquation(rows,form);
    if (!rows) return null;
  }
  return integerLattice(rows,dimension);
}

function changeForm(form, { basis,dimension }) {
  const result=zeros(dimension+1);
  result[0]=form[0];
  for (let i=0;i<basis.length;i++)
    for (let j=0;j<=dimension;j++) result[j]+=form[i+1]*basis[i][j];
  return result;
}

function maybeNonnegative(forms, dimension) {
  let rows=forms;
  const active=Array.from({length:dimension},(_,i)=>i+1);
  while (true) {
    if (rows.some(row=>row[0]<0n && row.slice(1).every(c=>c===0n))) return false;
    if (active.length===0) return true;
    const sizes=active.map(j=>[
      rows.filter(row=>row[j]>0n).length*rows.filter(row=>row[j]<0n).length,j]);
    sizes.sort(([a],[b])=>a-b);
    const [,j]=sizes[0];
    active.splice(active.indexOf(j),1);
    const positive=rows.filter(row=>row[j]>0n);
    const negative=rows.filter(row=>row[j]<0n);
    if (positive.length*negative.length>400) return true;
    const next=rows.filter(row=>row[j]===0n);
    for (const x of positive) for (const y of negative)
      next.push(primitive(x.map((c,i)=>x[j]*y[i]-y[j]*c)));
    rows=[...new Map(next.map(row=>[row.join(),row])).values()];
  }
}

const at = (poly,i,j) => i<=j ? poly[i][j] : poly[j][i];
const productAt = (a,b,i,j) => a[i]*b[j]+(i===j ? 0n : a[j]*b[i]);
function squareRoot(n) {
  if (n<0n) return undefined;
  if (n<2n) return n;
  let r=1n<<BigInt(Math.ceil(n.toString(2).length/2));
  while (true) {
    const next=(r+n/r)/2n;
    if (next>=r) return r*r===n ? r : undefined;
    r=next;
  }
}

function factorQuadratic(poly) {
  const size=poly.length;
  const pair=Array.from({length:size},(_,i)=>i);
  const p=pair.find(i=>poly[i][i]!==0n);
  if (p!==undefined) {
    const A=poly[p][p];
    const B=pair.map(j=>j===p?0n:at(poly,p,j));
    const discriminant=(i,j)=>i===p||j===p ? 0n :
      productAt(B,B,i,j)-4n*A*at(poly,i,j);
    const j=pair.find(i=>discriminant(i,i)!==0n);
    const root=zeros(size);
    if (j!==undefined) {
      root[j]=squareRoot(discriminant(j,j));
      if (root[j]===undefined) return undefined;
      for (const i of pair) if (i!==j) {
        if (discriminant(i,j)%(2n*root[j])!==0n) return undefined;
        root[i]=discriminant(i,j)/(2n*root[j]);
      }
    }
    if (pair.some(i=>pair.some(j=>j>=i&&productAt(root,root,i,j)!==discriminant(i,j))))
      return undefined;
    const first=B.map((c,i)=>c+root[i]);
    const second=B.map((c,i)=>c-root[i]);
    first[p]=second[p]=2n*A;
    assert(pair.every(i=>pair.every(j=>j<i||productAt(first,second,i,j)===4n*A*at(poly,i,j))));
    return [primitive(first),primitive(second)];
  }
  const i=pair.find(i=>pair.some(j=>at(poly,i,j)!==0n));
  if (i===undefined) return undefined;
  const B=pair.map(j=>at(poly,i,j));
  const j=pair.find(j=>B[j]!==0n), A=B[j];
  const C=pair.map(p=>p===i ? A*A : A*at(poly,p,j));
  if (pair.some(p=>pair.some(q=>q>=p&&productAt(B,C,p,q)!==A*A*at(poly,p,q))))
    return undefined;
  return [primitive(B),primitive(C)];
}

function reduceQuadratics(polys, dimension) {
  const quadratic=[];
  for (let i=1;i<=dimension;i++) for (let j=i;j<=dimension;j++) quadratic.push([i,j]);
  const linear=Array.from({length:dimension+1},(_,i)=>[0,i]);
  const order=[...quadratic,...linear];
  const pivots=[];
  for (const poly of polys) {
    let row=order.map(([i,j])=>poly[i][j]);
    for (const [at,basis] of pivots)
      if (row[at]!==0n) row=primitive(row.map((c,i)=>basis[at]*c-row[at]*basis[i]));
    const pivot=row.findIndex(c=>c!==0n);
    if (pivot!==-1) pivots.push([pivot,row]);
  }
  const affines=pivots.filter(([pivot])=>pivot>=quadratic.length)
    .map(([,row])=>row.slice(quadratic.length));
  const reduced=pivots.filter(([pivot])=>pivot<quadratic.length).map(([,row])=>{
    const poly=Array.from({length:dimension+1},()=>zeros(dimension+1));
    order.forEach(([i,j],k)=>poly[i][j]=row[k]);
    return poly;
  });
  return { affines,reduced };
}


/**
 * Refine one affine integer chart. lowerLeft/lowerRight are lower bounds on
 * leaf counts; invariantDifference returns differences of exact quadratics.
 * Every open chart is returned, with the primitive upper-triangular matrices.
 */
export function refineQuadraticChart(left, right, {
  lowerLeft, lowerRight, invariantDifference, extraObstruction,
}) {
  const outcomes = {};
  const remainders = [];
  function record(outcome) {
    outcomes[outcome] = (outcomes[outcome] ?? 0)+1;
    return true;
  }
  function refine(x,y,dimension) {
    if (x.length===y.length && (equalForms(x,y)||equalForms(x,y.toReversed()))) return record('identity');
    const bounds=[...x.map((row,i)=>row.map((v,j)=>j===0?v-BigInt(lowerLeft[i]):v)),
      ...y.map((row,i)=>row.map((v,j)=>j===0?v-BigInt(lowerRight[i]):v))];
    if (!maybeNonnegative(bounds,dimension)) return record('negative');
    const polys=quadraticCoefficients(params=>invariantDifference(
      x.map(row=>evaluate(row,params)),y.map(row=>evaluate(row,params))),dimension);
    const { affines,reduced }=reduceQuadratics(polys,dimension);
    const follow=equations=>{
      const lattice=latticeWithEquations(equations,dimension);
      if (!lattice) return record('noIntegerAffine');
      return refine(x.map(row=>changeForm(row,lattice)),
        y.map(row=>changeForm(row,lattice)),lattice.dimension);
    };
    if (affines.length) return follow(affines);
    for (const poly of [...polys,...reduced]) {
      const factors=factorQuadratic(poly);
      if (!factors) continue;
      const first=follow([factors[0]]);
      return equalForms([factors[0]],[factors[1]]) ? first : follow([factors[1]])&&first;
    }
    if (dimension<=4 && moduli.some(m=>!permitsResidue(polys,m,dimension))) return record('modular');
    if (extraObstruction?.(x,y,polys,dimension)) return record('extra');
    remainders.push({ x,y,polys,dimension });
    return false;
  }
  return { proved:refine(left,right,left[0].length-1),outcomes,remainders };
}
