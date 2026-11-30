import assert from 'node:assert/strict';
import { pathToFileURL } from 'node:url';
import { readHighPhaseFiles } from './six-high-phase-records.mjs';
import { quadraticCoefficients, roots, signedJet, varianceDistance } from './check-four-long-spine.mjs';
import { foldEndpointOptions, hasFullColumnRank } from './check-six-high-phase-field.mjs';
import { signedLinearForms } from './check-six-high-same-phases.mjs';
import { highPhaseDirectionModes, highQuadratic } from './check-six-high-same-polar.mjs';

const mod=(n,p)=>(n%p+p)%p;
const positions=[[0,0],[0,1],[0,2],[1,1],[1,2],[2,2]];
const words=[];
function generate(word) {
  if(word.length===6){words.push(word);return;}
  for(let c=0;c<4;c++) if(c!==word.at(-1)) generate([...word,c]);
}
generate([]);
assert.equal(words.length,972);

function power(base,n,m) {
  let result=1n;
  for(let k=n;k>0n;k>>=1n,base=base*base%m) if(k&1n) result=result*base%m;
  return result;
}

const atPoints=new Map();
function unitPoints(period,prime) {
  const key=[period,prime].join();
  if(atPoints.has(key)) return atPoints.get(key);
  const p=BigInt(prime), P=BigInt(period), square=p*p, result=[];
  for(let base=1;base<prime;base++) for(let lift=0;lift<3;lift++){
    const q=BigInt(base+lift*prime), colors=[1n,q,q*q,q*q*q];
    const S=colors.reduce((a,b)=>a+b,0n), factors=colors.map(v=>S-v);
    const x=factors.map(v=>power(v,P,square));
    if(x.some(v=>v%p!==1n)) continue;
    result.push({colors:colors.map(v=>v%p),factors:factors.map(v=>v%p),lambda:x.map(v=>Number((v-1n)/p))});
  }
  atPoints.set(key,result);
  return result;
}

function exponentLine(phase,period,prime,{colors,factors,lambda}) {
  const p=BigInt(prime), half=(prime+1)/2;
  const local=phase.map(e=>factors.map((L,c)=>
    L===0n ? 0 : Number(colors[c]*power(L,BigInt(mod(e,period)),p)%p)));
  const row=Array(9).fill(0);
  for(const word of words) {
    let weight=1;
    for(const [j,c] of word.entries()) weight=weight*local[j][c]%prime;
    const differences=[0,1,2].map(j=>lambda[word[j]]-lambda[word[5-j]]);
    for(let j=0;j<3;j++) row[j]+=weight*(lambda[word[j]]+lambda[word[5-j]]);
    for(const [k,[i,j]] of positions.entries())
      row[k+3]+=weight*differences[i]*differences[j]*(i===j?half:1);
  }
  return row.map(n=>mod(n,prime));
}

function gramRows(phase,period) {
  const at=a=>{
    const e=phase.map((r,i)=>BigInt(r)+BigInt(period)*(i<3?a[i]:-a[5-i]));
    const w=e.reduce((s,n,i)=>s+(i%2?-n:n),0n);
    return [w*w,...highQuadratic(e),varianceDistance(e,6),
      ...roots.flatMap(root=>signedJet(e,root).slice(4))];
  };
  const zero=[0n,0n,0n], origin=at(zero), single=zero.map((_,i)=>at(zero.with(i,1n)));
  for(const [i,delta] of single.entries())
    assert.deepEqual(delta,at(zero.with(i,-1n)));
  const cols=positions.map(([i,j])=>i===j?single[i].map((v,k)=>v-origin[k]):
    at(zero.with(i,1n).with(j,1n)).map((v,k)=>v+origin[k]-single[i][k]-single[j][k]));
  return origin.map((_,j)=>[0n,0n,0n,...cols.map(col=>col[j])]);
}

// Exact equality on a reflection-symmetric phase is identified up to reversal.
export function palindromeCertificate(phase,{period=12,primes=[13,7,5,37,61],extraPoints=()=>[]}={}) {
  assert(phase.length===6&&phase.every((e,i)=>e===phase[5-i])&&period%4===0);
  const affine=signedLinearForms(phase).map(row=>[
    ...[0,1,2].map(j=>BigInt(row[j]+row[5-j])),...Array(6).fill(0n)]);
  const gram=gramRows(phase,period), invariant=[...affine,...gram];
  for(const prime of primes) {
    const p=BigInt(prime), rows=invariant.map(row=>row.map(v=>Number(mod(v,p))));
    if(hasFullColumnRank(rows,9,prime)) return {prime,kind:'invariants'};
    for(const point of unitPoints(period,prime)) {
      rows.push(exponentLine(phase,period,prime,point));
      if(hasFullColumnRank(rows,9,prime)) return {prime,kind:'units'};
    }
    for(const point of extraPoints(period,prime)) {
      rows.push(exponentLine(phase,period,prime,point));
      if(hasFullColumnRank(rows,9,prime)) return {prime,kind:'hensel',point:point.lift,rows};
    }
  }
  return null;
}

function vectors(model) {
  const ghosts=model.removed.map(node=>node.i);
  const retained=model.nodes.map(node=>node.i), n=Math.floor(retained.length/2);
  const coordinate=indices=>Array.from({length:6},(_,i)=>indices.includes(i)?1n:0n);
  const pair=Array.from({length:n},(_,i)=>[retained[i],retained.at(-i-1)]);
  const symmetric=pair.map(coordinate);
  if(retained.length%2) symmetric.push(coordinate([retained[n]]));
  const core=pair.map(([i,j])=>coordinate([i]).map((n,k)=>n-(k===j?1n:0n)));
  const ordinary=[...ghosts.map(i=>coordinate([i])),...symmetric];
  const quadratic=[];
  for(let i=0;i<n;i++) for(let j=i;j<n;j++) quadratic.push([ordinary.length+i,ordinary.length+j]);
  for(let i=0;i<ghosts.length;i++) for(let j=0;j<n;j++) quadratic.push([i,ordinary.length+j]);
  return {ordinary,core,quadratic,ghosts:ghosts.length};
}

function reflectedCoefficients(origin,period,{ordinary,core,quadratic,ghosts}) {
  const basis=[...ordinary,...core], width=basis.length;
  const at=parameters=>{
    const e=origin.map((r,j)=>BigInt(r)+BigInt(period)*
      parameters.reduce((s,v,i)=>s+v*basis[i][j],0n));
    const w=e.reduce((s,n,i)=>s+(i%2?-n:n),0n);
    return [w*w,...highQuadratic(e),varianceDistance(e,6),
      ...roots.flatMap(root=>signedJet(e,root).slice(4))];
  };
  const baseline=at(Array(width).fill(0n));
  const polynomials=quadraticCoefficients(v=>at(v).map((u,i)=>u-baseline[i]),width);
  const rows=[];
  for(const poly of polynomials) {
    const start=ordinary.length+1;
    if(poly[0].slice(start).some(n=>n!==0n)) continue;
    if(poly.slice(1+ghosts,start).some(row=>row.slice(start).some(n=>n!==0n))) continue;
    rows.push([...Array(ordinary.length).fill(0n),...quadratic.map(([i,j])=>poly[i+1][j+1])]);
  }
  for(const row of signedLinearForms(origin)) {
    const at=v=>v.reduce((s,n,j)=>s+n*BigInt(row[j]),0n);
    if(core.some(v=>at(v)!==0n)) continue;
    rows.push([...ordinary.map(at),...Array(quadratic.length).fill(0n)]);
  }
  return rows;
}

function reflectedLine(origin,period,prime,{colors,factors,lambda},{ordinary,core,quadratic}) {
  const p=BigInt(prime), half=(prime+1)/2;
  const local=origin.map(e=>factors.map((L,c)=>
    Number(colors[c]*power(L,BigInt(mod(e,period)),p)%p)));
  const row=Array(ordinary.length+quadratic.length).fill(0);
  const basis=[...ordinary,...core].map(v=>v.flatMap((n,i)=>n!==0n?[[i,Number(n)]]:[]));
  for(const word of words){
    let weight=1;
    for(const [j,c] of word.entries()) weight=weight*local[j][c]%prime;
    const values=basis.map(v=>v.reduce((s,[i,n])=>s+n*lambda[word[i]],0));
    for(let i=0;i<ordinary.length;i++) row[i]+=weight*values[i];
    for(const [k,[i,j]] of quadratic.entries())
      row[ordinary.length+k]+=weight*values[i]*values[j]*(i===j?half:1);
  }
  return row.map(n=>mod(n,prime));
}

export function ghostReflectionCertificate(phase,{period=12,primes=[13,7,5,37,61]}={}) {
  assert(phase.length===6&&period%4===0);
  const digits=phase.map(e=>mod(e,period));
  for(const model of foldEndpointOptions(digits,period)) {
    if(model.nodes.some((n,i)=>n.e!==model.nodes.at(-i-1).e)) continue;
    const origin=digits.slice();
    for(const node of model.removed) origin[node.i]=-node.offset;
    for(const node of model.nodes) origin[node.i]=node.e-node.offset;
    assert(origin.every((n,i)=>mod(n,period)===digits[i]));
    const v=vectors(model), width=v.ordinary.length+v.quadratic.length;
    const sources=reflectedCoefficients(origin,period,v);
    for(const prime of primes) {
      const p=BigInt(prime);
      const rows=sources.map(row=>row.map(n=>Number(mod(n,p))));
      for(const point of unitPoints(period,prime)) {
        rows.push(reflectedLine(origin,period,prime,point,v));
        if(hasFullColumnRank(rows,width,prime)) return {prime,remainingLength:model.nodes.length,width};
      }
    }
  }
  return null;
}

function main() {
  for(const {path,candidates} of readHighPhaseFiles(process.argv.slice(2),'diagnostic',highPhaseDirectionModes)) {
    const stats={path,types:0,closed:0,open:0,primes:{}};
    for(const {phase,palindromic} of candidates){
      if(!palindromic&&!process.env.SIX_SPINE_GHOSTS) continue;
      stats.types++;
      const cert=palindromic&&palindromeCertificate(phase)||
        (process.env.SIX_SPINE_GHOSTS&&ghostReflectionCertificate(phase));
      if(cert) {
        stats.closed++;
        const key=[cert.prime,cert.kind??'ghost'].join(':');
        stats.primes[key]=(stats.primes[key]??0)+1;
      } else {
        stats.open++;
        if(process.env.SIX_SPINE_RESIDUALS) console.log(JSON.stringify({phase,palindromic}));
      }
    }
    console.log(JSON.stringify(stats));
  }
}
if(process.argv[1]&&pathToFileURL(process.argv[1]).href===import.meta.url) main();
