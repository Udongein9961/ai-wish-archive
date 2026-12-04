import assert from 'node:assert/strict';
import { writeFileSync } from 'node:fs';
import { specialization } from './coloring-polynomial.mjs';
import { fiveSpineExpansion } from './five-spine-cubic-expansion.mjs';
import { addEquation, substitute, variable } from './verify-seven-mark-energy.mjs';

const [option,filename] = process.argv.slice(2);
assert(option === undefined || (option === '--lean' && filename));

const { remainder: jet, verify: verifyExpansion } = fiveSpineExpansion(5);
const mod = (x,n) => (x%n+n)%n;

const ind = (a,b) => Number(a===b);
function invariants(e) {
  const [a,b,c,d,z]=e;
  const A=a+c+z,B=b+d,x=a-z,y=b-d;
  const h5=ind(b,5)+ind(d,5),h6=ind(b,6)+ind(d,6),end=ind(a,5)+ind(z,5);
  const Q=3*c*(c+1)+2*x*x+y*y-2*x*y+2*((B+3)*h5+h6+2*end+4*ind(c,5));
  let V=0;
  for (let i=0;i<5;i++) for (let j=0;j<5;j++) V+=(e[i]-3)*(e[j]-3)*((-1)**Math.abs(i-j))*3**(4-Math.abs(i-j));
  let prefix=0, evenPrefixes=0;
  for (const leaf of e.slice(0,-1)) {
    prefix += leaf+1;
    if (prefix%2===0) evenPrefixes++;
  }
  const parityKey=(A+B+5)%2===0 ? evenPrefixes : 'odd';
  return { A,B,c,h6,end,Q,V,parityKey };
}

function* range(min,max) { for (let i=min;i<=max;i++) yield i; }
function* representatives(left) {
  for (const a of range(5,14)) for (const b of range(left?5:6,left?5:14))
    for (const c of range(left?5:6,14)) for (const d of range(left?7:6,14)) for (const e of range(5,14)) {
      if (!left && (b>d || (b===d && a>e))) continue;
      yield [a,b,c,d,e];
    }
}

function model(e,result) {
  const { A,B,c }=invariants(e);
  const base=[BigInt(A),BigInt(B),BigInt(c),...result.slice(4)];
  const columns=e.flatMap((v,i)=>{
    if (v<9) return [];
    const next=e.map((v,j)=>i===j?v+6:v);
    const modified=invariants(next);
    return [[BigInt(modified.A-A),BigInt(modified.B-B),BigInt(modified.c-c),
      ...jet(next).slice(4).map((x,j)=>x-result[j+4])]];
  });
  return { base,columns };
}

function key(info,j,side) {
  return [mod(info.A,6),mod(info.B,6),mod(info.c+side,6),mod(info.Q,6),mod(info.V,12),...j.slice(0,4)].join(',');
}
const left = new Map();
let leftTypes=0,rightTypes=0,compared=0;
for (const e of representatives(true)) {
  const info=invariants(e),j=jet(e),k=key(info,j,1);
  if (!left.has(k)) left.set(k,[]);
  left.get(k).push({ e,info,j });
  leftTypes++;
}

const counts={ inconsistent:0,negative:0,noninteger:0,open:0 };
const parityClasses=[];
const certificates=[];

function leanCertificate(index,left,right,columns) {
  const names=columns.slice(1).map((_,i)=>`n${i+1}`);
  const binders=names.length===0 ? '' : ` (${names.join(' ')} : Int)`;
  const assumptions=names.map((name,i)=>`    (hn${i+1} : 0 ≤ ${name})`);
  for (let i=0;i<columns[0].length;i++) {
    const [c,...terms]=columns.map(column=>column[i]);
    if (c===0n && terms.every(x=>x===0n)) continue;
    const sum=[`(${c} : Int)`,...terms.flatMap((x,j)=>x===0n?[]:[`(${x}) * ${names[j]}`])].join(' + ');
    assumptions.push(`    (h${i+1} : ${sum} = 0)`);
  }
  return [`-- ${left.join(', ')} versus ${right.join(', ')}`,`theorem case${index}${binders}`,
    ...assumptions,'    : False := by omega',''].join('\n');
}

for (const e of representatives(false)) {
  const info=invariants(e),j=jet(e),k=key(info,j,0);
  rightTypes++;
  for (const X of left.get(k)??[]) {
    if ((X.info.c+info.h6)%2!==1) continue;
    if (X.e[2]<9 && e[2]<9 && e[2]!==X.e[2]+1) continue;
    compared++;
    const A=X.model??=model(X.e,X.j),B=model(e,j);
    const all=[A.base.map((a,i)=>a-B.base[i]+(i===2?1n:0n)),...A.columns,...B.columns.map(x=>x.map(n=>-n))];
    let rows=[];
    for (let i=0;i<all[0].length;i++) {
      const f=all.map(x=>x[i]);
      if (!substitute(rows,f,1n).exponent.some(n=>n!==0n)) continue;
      rows=addEquation(rows,f);
      if (!rows) break;
    }
    if (!rows) {
      counts.inconsistent++;
      if (filename) certificates.push(leanCertificate(certificates.length+1,X.e,e,all));
      continue;
    }
    let reason='open';
    for (let i=1;i<all.length;i++) {
      const data=substitute(rows,variable(all.length-1,i),1n);
      if (data.exponent[0]<0n && data.exponent.slice(1).every(x=>x<=0n)) { reason='negative'; break; }
      if (data.exponent[0]%data.denominator!==0n && data.exponent.slice(1).every(x=>x===0n)) { reason='noninteger'; break; }
    }
    counts[reason]++;
    if (reason==='open') {
      assert.notEqual(X.info.parityKey,info.parityKey);
      assert.equal(typeof X.info.parityKey,'number');
      assert.equal(typeof info.parityKey,'number');
      parityClasses.push([X.e,e,X.info.parityKey,info.parityKey]);
    }
    if (filename && reason!=='open') certificates.push(leanCertificate(certificates.length+1,X.e,e,all));
  }
}
assert.deepEqual(counts,{inconsistent:1371,negative:122,noninteger:0,open:5});
assert.equal(parityClasses.length,5);

let polynomialChecks=0;
const samples=[...parityClasses.flatMap(([x,y])=>[x,y]),[18,5,20,9,8],[7,6,21,8,18]];
for (let i=0;i<80;i++) samples.push(Array.from({length:5},(_,j)=>5+((i*(2*j+3)+j*j+i*i)%12)));
for (const e of samples) {
  const { parityKey }=invariants(e);
  const P=specialization(e.map(n=>n+1));
  verifyExpansion(e,P);
  const valueAtMinusOne=P.reduce((sum,p,i)=>sum+((-1n)**BigInt(i%2))*p,0n);
  const expected=typeof parityKey==='number' ? -4n*(-3n)**BigInt(parityKey) : 0n;
  assert.equal(valueAtMinusOne,expected);
  polynomialChecks++;
}

if (filename) writeFileSync(filename,['import Lean','','set_option warningAsError true',
  'set_option linter.unusedVariables false','','namespace FiveSpineCubicBoundaryArithmetic','',
  ...certificates,...certificates.map((_,i)=>`#print axioms case${i+1}`),'',
  'end FiveSpineCubicBoundaryArithmetic',''].join('\n'));

console.log({leftTypes,rightTypes,compared,counts,polynomialChecks});
for (const [x,y,first,second] of parityClasses) {
  console.log(`${x} / ${y}: even prefixes ${first} / ${second}`);
}
