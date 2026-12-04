import assert from 'node:assert/strict';
import { writeFileSync } from 'node:fs';
import { specialization } from './coloring-polynomial.mjs';
import { fiveSpineExpansion } from './five-spine-cubic-expansion.mjs';
import { addEquation, substitute } from './verify-seven-mark-energy.mjs';
import { evaluate, integerLattice, moduli, permitsResidue, quadraticCoefficients, roots,
  signedJet, varianceDifference } from './check-four-long-spine.mjs';

const firstFree = 7;
const [option, outputFile] = process.argv.slice(2);
assert(option === undefined || (option === '--lean' && outputFile));
const { remainder, verify } = fiveSpineExpansion(3);
const mod = (value, modulus = 6n) => (value % modulus + modulus) % modulus;
const indic = value => BigInt(value);
function features(leaves) {
  const [a,b,c,d,e] = leaves.map(BigInt);
  const E4 = indic(a === 4n) + indic(e === 4n);
  return {
    A: a+c+e, B: b+d, center: c, correction: 2n*E4+4n*indic(c === 4n),
    jet: remainder(leaves)
  };
}

function makeType(leaves) {
  const f = features(leaves);
  const key = [mod(f.A),mod(f.B),mod(f.center+f.correction),...f.jet.slice(0,4)].join(',');
  return { leaves, f, key };
}

function affineColumns(type) {
  const coords = f => [f.A,f.B,f.center+f.correction,...f.jet.slice(4)];
  const base = coords(type.f);
  const columns = type.leaves.flatMap((value,i) => {
    if (value < firstFree) return [];
    const next = type.leaves.map((v,j) => j === i ? v+6 : v);
    return [coords(features(next)).map((v,j) => v-base[j])];
  });
  return [base,...columns];
}

function affineSystem(left,right) {
  const [a,...as] = left.affine ??= affineColumns(left);
  const [b,...bs] = right.affine ??= affineColumns(right);
  const columns = [a.map((v,i) => v-b[i]),...as,...bs.map(col => col.map(v => -v))];
  let rows = [];
  for (let i=0;i<a.length;i++) {
    const form = columns.map(col => col[i]);
    if (substitute(rows,form,1n).exponent.every(v => v === 0n)) continue;
    rows = addEquation(rows,form);
    if (!rows) return { reason:'inconsistent' };
  }
  for (let i=1;i<columns.length;i++) {
    const coordinate = columns.map((_,j) => indic(i === j));
    const { exponent,denominator } = substitute(rows, coordinate, 1n);
    if (exponent[0] < 0n && exponent.slice(1).every(v => v <= 0n)) return { reason:'negative' };
    if (exponent[0] % denominator !== 0n && exponent.slice(1).every(v => v === 0n)) {
      return { reason:'notAnInteger' };
    }
  }
  const lattice = integerLattice(rows,columns.length-1);
  return lattice ? { lattice } : { reason:'noIntegerLattice' };
}

function shapes(left,right,{ basis,dimension }) {
  let index = 0;
  const forms = [left,right].map(type => type.leaves.map(value => {
    const form = value < firstFree ? Array(dimension+1).fill(0n) : basis[index++].map(n => 6n*n);
    form[0] += BigInt(value);
    return form;
  }));
  assert.equal(index,basis.length);
  return forms;
}

function choose(n,k) {
  let value = 1n;
  for (let j=1n;j<=k;j++) value = value*(n-j+1n)/j;
  return value;
}

const spineWords = [];
function addWords(word) {
  if (word.length === 5) {
    spineWords.push(word);
    return;
  }
  for (const color of [0,1,2,3]) if (word.at(-1) !== color) addWords([...word,color]);
}
addWords([]);

function wordsFor(type) {
  return spineWords.flatMap(word => {
    const weight = word.reduce((total,color,i) => total+(color === 0 ? type.leaves[i] : color),0);
    return weight <= 11 ? [{word,index:11-weight}] : [];
  });
}

// From the least power in each leaf factor. j single-leaf increments of each size.
const increments = [[1,2],[2,3],[1,3],[1,2]];
function leafProductAt(exponents,index) {
  let series = [1n,...Array(index).fill(0n)];
  for (const [color,n] of exponents.entries()) {
    const [u,v] = increments[color], next = Array(index+1).fill(0n);
    for (let j=0;j<=index;j++) for (let r=0;u*r<=j;r++) {
      if ((j-u*r)%v !== 0) continue;
      const s = (j-u*r)/v;
      const ways = choose(n,BigInt(r))*choose(n-BigInt(r),BigInt(s));
      for (let t=0;t+j<=index;t++) next[t+j] += ways*series[t];
    }
    series = next;
  }
  return series[index];
}

function eleventh(wordData,leaves) {
  let value = 0n;
  for (const {word,index} of wordData) {
    const exponents = [0n,0n,0n,0n];
    for (const [i,color] of word.entries()) exponents[color] += leaves[i];
    value += leafProductAt(exponents,index);
  }
  return value;
}

const buckets = new Map();
for (let a=4;a<=12;a++) for (let c=4;c<=12;c++) for (let d=4;d<=12;d++) for (let e=4;e<=12;e++) {
  const type = makeType([a,3,c,d,e]);
  const bucket = buckets.get(type.key) ?? [];
  bucket.push(type);
  buckets.set(type.key,bucket);
}
const stats = {types:9**4, compared:0,inconsistent:0,negative:0,notAnInteger:0,noIntegerLattice:0,
  lattices:0,charts:0,excluded:0,unresolved:0,modulusCounts:{}};
const certificates = new Map();
for (const bucket of buckets.values()) for (const left of bucket) for (const right of bucket) {
  const gap = left.f.correction-right.f.correction;
  if (gap <= 0n) continue;
  const lower = left.f.center, upper = right.f.center;
  if (lower < firstFree && upper < firstFree && upper-lower !== gap) continue;
  if (lower >= firstFree && upper < firstFree) continue;
  if (lower < firstFree && upper >= firstFree && lower+gap < upper) continue;
  stats.compared++;
  const {reason,lattice} = affineSystem(left,right);
  if (reason) {
    stats[reason]++;
    continue;
  }
  stats.lattices++;
  const {dimension} = lattice;
  const [x,y] = shapes(left,right,lattice);
  const wordsX = wordsFor(left), wordsY = wordsFor(right);
  for (let mask=0;mask<2**dimension;mask++) {
    stats.charts++;
    const parity = Array.from({length:dimension},(_,i) => BigInt(mask >> i & 1));
    function valuesAt(params) {
      const point = params.map((v,i) => 2n*v+parity[i]);
      const a = x.map(f => evaluate(f,point)), b = y.map(f => evaluate(f,point));
      const jets = roots.flatMap(root => {
        const jetL = signedJet(a,root), jetR = signedJet(b,root);
        return jetL.map((p,i) => p-jetR[i]);
      });
      return [varianceDifference(a,b),eleventh(wordsX,a)-eleventh(wordsY,b),...jets];
    }
    const polynomials = quadraticCoefficients(valuesAt,dimension);
    const modulus = moduli.find(p => !permitsResidue(polynomials,p,dimension));
    assert.notEqual(modulus,undefined,`unresolved: ${left.leaves} / ${right.leaves}, parity ${mask}`);
    stats.excluded++;
    stats.modulusCounts[modulus] = (stats.modulusCounts[modulus]??0)+1;
    if (outputFile) {
      let necessary = polynomials.slice();
      for (const poly of polynomials) {
        const without = necessary.filter(other => other !== poly);
        if (!permitsResidue(without,modulus,dimension)) necessary = without;
      }
      const reduced = necessary.map(poly => poly.flatMap((row,i) => row.flatMap((value,j) => {
        const k = mod(value,BigInt(modulus));
        return k === 0n ? [] : [`(${i}, ${j}, ${k})`];
      })));
      const form = `(${modulus}, ${dimension}, [${reduced.map(row => `[${row.join(', ')}]`).join(', ')}])`;
      certificates.set(form,(certificates.get(form)??0)+1);
    }
  }
}

let polynomialChecks = 0;
for (let i=0;i<54;i++) {
  const leaves = Array.from({length:5},(_,j) => j===1 ? 3 : 4+(i*(j+2)+i*i+5*j*j)%18);
  const polynomial = specialization(leaves.map(x => x+1));
  const wordData = wordsFor(makeType(leaves));
  assert.equal(eleventh(wordData,leaves.map(BigInt)),polynomial[11]);
  verify(leaves,polynomial);
  polynomialChecks++;
}
assert.deepEqual(stats,{types:6561,compared:2482,inconsistent:1011,negative:1281,notAnInteger:53,
  noIntegerLattice:61,lattices:76,charts:315,excluded:315,unresolved:0,modulusCounts:{2:313,3:2}});
if (outputFile) {
  const source = [
    '-- Generated by check-five-spine-even-three-centers.mjs --lean.',
    'import Lean', '', 'set_option warningAsError true', '',
    'namespace FiveSpineEvenThreeCentersArithmetic', '',
    'abbrev Term := Nat × Nat × Nat', '',
    'def digits (m : Nat) : Nat → List (List Nat)',
    '  | 0 => [[]]',
    '  | d+1 => (List.range m).flatMap fun x => (digits m d).map (x :: ·)', '',
    'def vanishes (m : Nat) (point : List Nat) (terms : List Term) : Bool :=',
    '  let values := 1 :: point',
    '  (terms.foldl (fun s (i,j,c) => s + c * values[i]! * values[j]!) 0) % m == 0', '',
    'def impossible (entry : Nat × Nat × List (List Term)) : Bool :=',
    '  let (m,d,equations) := entry',
    '  (digits m d).all fun point => !(equations.all (vanishes m point))', '',
    'def certificates : List (Nat × (Nat × Nat × List (List Term))) := ['
  ];
  source.push(...[...certificates].map(([form,count]) => `  (${count}, ${form}),`));
  source.push(']', '', 'theorem certificateCount :',
    '    (certificates.map Prod.fst).sum = 315 := by decide +kernel', '',
    'set_option maxRecDepth 16384 in',
    'theorem allCertificates : certificates.all (fun entry => impossible entry.2) = true := by',
    '  decide +kernel', '', '#print axioms certificateCount', '#print axioms allCertificates',
    '', 'end FiveSpineEvenThreeCentersArithmetic', '');
  writeFileSync(outputFile,source.join('\n'));
}
console.log({...stats,polynomialChecks,...(outputFile ? {distinctCertificates:certificates.size} : {})});
