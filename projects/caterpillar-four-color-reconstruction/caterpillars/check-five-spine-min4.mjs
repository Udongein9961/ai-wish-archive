import assert from 'node:assert/strict';
import { writeFileSync } from 'node:fs';
import { specialization } from './coloring-polynomial.mjs';
import { fiveSpineExpansion } from './five-spine-cubic-expansion.mjs';
import { addEquation, gcd, substitute } from './verify-seven-mark-energy.mjs';
import { evaluate, integerLattice, moduli, permitsResidue, quadraticCoefficients, roots,
  signedJet, varianceDifference } from './check-four-long-spine.mjs';

const { remainder,verify:verifyExpansion } = fiveSpineExpansion(4);
const firstFree = 8;
const period = 6;
const mod = (x,n) => (x%n+n)%n;
const indicator = (a,b,c) => BigInt(Number(a===c)+Number(b===c));
const [option,filename] = process.argv.slice(2);
assert(option === undefined || (option === '--lean' && filename));
const residueCertificates = [];

function typeOf(leaves) {
  const [a,b,c,d,e] = leaves.map(BigInt);
  const evenFour = indicator(b,d,4n);
  const evenFive = indicator(b,d,5n);
  const evenSix = indicator(b,d,6n);
  const endFour = indicator(a,e,4n);
  const endFive = indicator(a,e,5n);
  const centerFour = BigInt(c===4n), centerFive = BigInt(c===5n);
  const centerCorrection = evenFive+2n*endFour+4n*centerFour;
  return { evenFour,evenFive,evenSix,endFour,endFive,centerFour,centerFive,centerCorrection };
}

// Twice J11 after removing the common term that depends on A,B and evenFour.
function reducedEleven(leaves,type) {
  const [a,b,c,d,e] = leaves;
  const B = b+d, T = a+c+e+B, x = a-e, y = b-d;
  const extra = (B+3n)*type.evenFive+type.evenSix+2n*type.endFive+4n*type.centerFive
    +(T+10n)*type.endFour+(2n*T+16n)*type.centerFour;
  return 3n*c*(c+1n)+2n*x*x+y*y-2n*x*y+2n*extra;
}

function invariants(leaves,type) {
  const [a,b,c,d,e] = leaves;
  const A = a+c+e, B = b+d;
  let prefix = 0n, evenPrefixes = 0n;
  for (const value of leaves.slice(0,-1)) {
    prefix += value+1n;
    if (prefix%2n===0n) evenPrefixes++;
  }
  const parityKey = (A+B+5n)%2n===0n ? evenPrefixes : 'odd';
  return { A,B,c,parityKey,Q:reducedEleven(leaves,type),V:varianceDifference(leaves,Array(5).fill(3n)) };
}

function* types() {
  for (let a=4;a<=13;a++) for (let b=4;b<=13;b++) for (let c=4;c<=13;c++) {
    for (let d=b;d<=13;d++) for (let e=4;e<=13;e++) {
      if (b===d && a>e) continue;
      yield [a,b,c,d,e];
    }
  }
}

function readType(leaves) {
  const type = typeOf(leaves);
  const info = invariants(leaves.map(BigInt),type);
  const jet = remainder(leaves);
  const key = [type.evenFour,mod(info.A,6n),mod(info.B,6n),mod(info.c+type.centerCorrection,6n),
    mod(info.Q,6n),mod(info.V,12n),info.parityKey,...jet.slice(0,4)].join(',');
  return { leaves,type,info,jet,key };
}

function affineColumns(record) {
  const { leaves,info,jet } = record;
  const base = [info.A,info.B,info.c,...jet.slice(4)];
  const columns = leaves.flatMap((weight,i) => {
    if (weight<firstFree) return [];
    const shifted = leaves.map((value,j) => i===j ? value+period : value);
    const next = invariants(shifted.map(BigInt),record.type);
    return [[next.A-info.A,next.B-info.B,next.c-info.c,...remainder(shifted).slice(4).map((x,j) => x-jet[j+4])]];
  });
  return [base,columns];
}

function affineSystem(X,Y,centerChange) {
  const [x,colsX] = X.affine ??= affineColumns(X);
  const [y,colsY] = Y.affine ??= affineColumns(Y);
  const columns = [x.map((v,i) => v-y[i]+(i===2 ? centerChange : 0n)),...colsX,...colsY.map(col => col.map(v => -v))];
  let rows = [];
  for (let i=0;i<x.length;i++) {
    const form = columns.map(column => column[i]);
    if (substitute(rows,form,1n).exponent.every(v => v===0n)) continue;
    rows = addEquation(rows,form);
    if (rows===null) return { status:'inconsistent' };
  }
  if (rows.some(([,row]) => row[0]%row.slice(1).reduce(gcd,0n)!==0n)) return { status:'divisor' };
  if (rows.some(([,row]) => row[0]>0n && row.slice(1).every(v => v>=0n))) return { status:'negative' };
  return { status:'survived',rows,count:columns.length-1 };
}

function shapesInLattice(X,Y,{ basis,dimension }) {
  let index = 0;
  const shapes = [X,Y].map(record => record.leaves.map(e => {
    const form = e<firstFree ? Array(dimension+1).fill(0n) : basis[index++].map(v => 6n*v);
    form[0] += BigInt(e);
    return form;
  }));
  assert.equal(index,basis.length);
  return shapes;
}

function testCharts(X,Y,lattice,report) {
  const [formsX,formsY] = shapesInLattice(X,Y,lattice);
  const { dimension } = lattice;
  for (let mask=0;mask<2**dimension;mask++) {
    report.charts++;
    const parity = Array.from({length:dimension},(_,i) => BigInt(mask>>i&1));
    function valuesAt(params) {
      const point = params.map((v,i) => 2n*v+parity[i]);
      const A = formsX.map(f => evaluate(f,point)), B = formsY.map(f => evaluate(f,point));
      const jets = roots.flatMap(root => {
        const left = signedJet(A,root), right = signedJet(B,root);
        return left.map((v,i) => v-right[i]);
      });
      return [varianceDifference(A,B),reducedEleven(A,X.type)-reducedEleven(B,Y.type),...jets];
    }
    const atOrigin = valuesAt(Array(dimension).fill(0n));
    const constantJet = [2,3,8,9];
    if (constantJet.some(i => atOrigin[i]!==0n)) {
      report.rootValues++;
      continue;
    }
    const polys = quadraticCoefficients(valuesAt,dimension);
    const modulus = moduli.find(p => !permitsResidue(polys,p,dimension));
    assert.notEqual(modulus,undefined,`Unresolved ${X.leaves}/${Y.leaves} in parity chart ${mask}`);
    report.modular++;
    report.modulusCounts[modulus] = (report.modulusCounts[modulus]??0)+1;
    if (filename && modulus>3) {
      residueCertificates.push({ X:X.leaves,Y:Y.leaves,mask,modulus,dimension,polys });
    }
  }
}

const buckets = new Map();
let representativeCount = 0, compared = 0;
for (const leaves of types()) {
  const item = readType(leaves);
  if (!buckets.has(item.key)) buckets.set(item.key,[]);
  buckets.get(item.key).push(item);
  representativeCount++;
}
const affine = { inconsistent:0,divisor:0,negative:0,survived:0 };
const report = { noLattice:0,charts:0,rootValues:0,modular:0,modulusCounts:{} };
for (const group of buckets.values()) for (const X of group) for (const Y of group) {
  const delta = X.type.centerCorrection-Y.type.centerCorrection;
  if (delta<=0n) continue;
  if (Y.info.c<8n && (X.info.c>=8n || Y.info.c-X.info.c!==delta)) continue;
  compared++;
  const system = affineSystem(X,Y,delta);
  affine[system.status]++;
  if (system.status!=='survived') continue;
  const lattice = integerLattice(system.rows,system.count);
  if (lattice===null) report.noLattice++;
  else testCharts(X,Y,lattice,report);
}

function choose(n,k) {
  let result = 1n;
  for (let j=0n;j<k;j++) result = result*(n-j)/(j+1n);
  return result;
}

function verifyPolynomial(leaves) {
  const e = leaves.map(BigInt), type = typeOf(leaves), {A,B,c} = invariants(e,type);
  const T = A+B;
  const polynomial = specialization(leaves.map(x => x+1));
  assert.equal(polynomial[8],B+3n);
  assert.equal(polynomial[9],choose(B,2n)+2n*A+2n*B+13n+type.evenFour);
  const positiveTen = choose(B,3n)+2n*choose(B,2n)+choose(A,2n)+A*B+10n*A+11n*B+c+14n;
  assert.equal(polynomial[10],positiveTen+(B+3n)*type.evenFour+type.centerCorrection);
  const elevenConstant = choose(B,4n)+A*choose(B,2n)+choose(A,2n)+4n*A*B+2n*B*B+
    2n*choose(B,3n)+choose(A,3n)+13n;
  const symmetric = 33n*A+24n*B+5n*A*A+7n*B*B+6n*A*B;
  assert.equal(2n*polynomial[11],2n*elevenConstant+symmetric+reducedEleven(e,type)+
    2n*type.evenFour*(choose(B,2n)+T+A+B+17n)+2n*BigInt(type.evenFour===2n));
  verifyExpansion(leaves,polynomial);
  for (const root of roots) {
    const jet = [0,1,2].flatMap(k => polynomial.slice(k).reduce(([a,b],coefficient,i) => {
      const [x,y] = root.power(i);
      const weight = coefficient*choose(BigInt(i+k),BigInt(k));
      return [a+x*weight,b+y*weight];
    },[0n,0n]));
    assert.deepEqual(jet,signedJet(e,root));
  }
}

const demonstrations = [[63,4,4,120,128],[52,4,8,120,135],[18,5,20,9,8],[7,6,21,8,18],
  [8,4,4,4,4],[4,5,4,12,9],[9,7,5,15,4]];
for (let i=0;i<126;i++) demonstrations.push(Array.from({length:5},(_,j) =>4+((i*(3+2*j)+i*i+2*j*j)%17)));
for (const leaves of demonstrations) verifyPolynomial(leaves);
assert.deepEqual(affine,{ inconsistent:18010,divisor:3381,negative:278,survived:550 });
assert.equal(report.charts,10427);
assert.equal(report.charts,report.rootValues+report.modular);

if (filename) {
  const source = [
    'import Lean', '', 'set_option warningAsError true', '', 'namespace FiveSpineFourLeafResidues', '',
    'abbrev Term := Nat × Nat × Nat', '',
    'def digits (m : Nat) : Nat → List (List Nat)',
    '  | 0 => [[]]',
    '  | d+1 => (List.range m).flatMap fun x => (digits m d).map (x :: ·)', '',
    'def obeys (m : Nat) (xs : List Nat) (terms : List Term) : Bool :=',
    '  let values := 1 :: xs',
    '  (terms.foldl (fun total (i,j,c) => total + c * values[i]! * values[j]!) 0) % m == 0', '',
    'def allows (m d : Nat) (system : List (List Term)) : Bool :=',
    '  (digits m d).any fun xs => system.all (obeys m xs)', '',
  ];
  for (const [index,{ X,Y,mask,modulus,dimension,polys }] of residueCertificates.entries()) {
    const reduced = polys.map(poly => poly.flatMap((row,i) => row.flatMap((coefficient,j) => {
      const residue = mod(coefficient,BigInt(modulus));
      return residue===0n ? [] : [`(${i}, ${j}, ${residue})`];
    }))).filter(terms => terms.length!==0);
    source.push(`-- ${X} versus ${Y}, parity chart ${mask}`, 'set_option maxRecDepth 16384 in',
      `theorem residue${index+1} : allows ${modulus} ${dimension}`, '    [');
    for (const terms of reduced) source.push(`      [${terms.join(', ')}],`);
    source.push('    ] = false := by decide +kernel', '');
  }
  for (let i=1;i<=residueCertificates.length;i++) source.push(`#print axioms residue${i}`);
  source.push('', 'end FiveSpineFourLeafResidues', '');
  writeFileSync(filename,source.join('\n'));
}
console.log({representativeCount,compared,affine,...report,polynomialChecks:demonstrations.length});
