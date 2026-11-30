import assert from 'node:assert/strict';
import { pathToFileURL } from 'node:url';
import { highPhaseFlags, readHighPhaseFiles } from './six-high-phase-records.mjs';
import { quadraticCoefficients, roots, signedJet, varianceDistance } from './check-four-long-spine.mjs';
import { unitLiftRows } from './leaf-exponent-lifting.mjs';
import { coefficientsThrough, wordsThrough } from './six-spine-coefficient-data.mjs';
import { gcd } from './verify-seven-mark-energy.mjs';
import { integralKernel } from './check-six-high-phase-field.mjs';
import { signedLinearForms } from './check-six-high-same-phases.mjs';

const oddRow=[1,0,1,0,1,0], alternating=[1,-1,1,-1,1,-1];
const mod=(n,p)=>(n%p+p)%p;
const dot=(u,v)=>u.reduce((s,n,i)=>s+n*v[i],0);
const dotBig=(u,v)=>u.reduce((s,n,i)=>s+n*v[i],0n);
const field=(n,p)=>Number(mod(n,BigInt(p)));
const cut=wordsThrough(Array(6).fill(7),13).filter(w=>w.weight>=10);

export function highQuadratic(leaves) {
  const [a,b,c,d,e,f]=leaves, T=a+b+c+d+e+f, h=b+e, K=2n*h+c+d;
  const x=a-f, z=c-d, w=a-b+c-d+e-f;
  const Z=z*z-4n*h;
  const Q=(-6n*K-2n*T+14n)*h+11n*h*h-4n*w*(x+z)+3n*x*x+4n*x*z+2n*z*z;
  return [Z,Q];
}

function fromSums([T,K,w,h,x,z]) {
  const end=T-K+h, centre=K-2n*h, y=x+z-w;
  return [end+x,h+y,centre+z,centre-z,h-y,end-x].map(n=>{
    assert.equal(n%2n,0n);
    return n/2n;
  });
}

function verifyQuadratic() {
  let checks=0;
  function run(prefix,remaining) {
    if(prefix.length<6) {
      for(let i=0;i<=remaining;i++) run([...prefix,2n*BigInt(i)],remaining-i);
      return;
    }
    const x=fromSums(prefix), section=fromSums([...prefix.slice(0,3),0n,0n,0n]);
    const [Z,Q]=highQuadratic(x);
    const positive=e=>coefficientsThrough(cut,e,13)[13];
    assert.equal(4n*(positive(x)-positive(section)),Q+prefix[1]*Z);
    checks++;
  }
  run([],3);
  assert.equal(checks,84);
}

function quadratics(phase) {
  const at=us=>{
    const leaves=phase.map((e,i)=>BigInt(e)+12n*us[i]);
    return [...highQuadratic(leaves),varianceDistance(leaves,6),
      ...roots.flatMap(root=>signedJet(leaves,root).slice(4))];
  };
  const base=at(Array(6).fill(0n));
  return quadraticCoefficients(us=>at(us).map((n,i)=>n-base[i]),6);
}

function projected(poly,B) {
  const k=B.length, lin=poly[0].slice(1), slope=B.map(v=>dotBig(v,lin));
  const H=B.map(v=>v.map((_,j)=>v.reduce((s,n,i)=>s+n*(i===j?2n:1n)*
    poly[Math.min(i,j)+1][Math.max(i,j)+1],0n)));
  const evaluate=v=>v.reduce((sum,n,i)=>sum+n*v.slice(i).reduce((s,r,j)=>s+r*poly[i+1][i+j+1],0n),0n);
  const square=B.map((v,i)=>B.map((u,j)=>i>j?0n:i===j?evaluate(v):dotBig(H[i],u)));
  assert.equal(square.length,k);
  return {slope,H,square};
}

function reduce(input,width,p) {
  const rows=input.map(row=>row.slice());
  const pivots=[];
  const inverse=Array.from({length:p},(_,n)=>{
    for(let i=1;i<p;i++) if(i*n%p===1) return i;
    return 0;
  });
  for(let col=0;col<width;col++){
    const j=rows.findIndex((row,i)=>i>=pivots.length&&row[col]!==0);
    if(j<0) continue;
    const at=pivots.length;
    [rows[at],rows[j]]=[rows[j],rows[at]];
    rows[at]=rows[at].map(n=>n*inverse[rows[at][col]]%p);
    for(const [i,row] of rows.entries()) if(i!==at&&row[col]!==0){
      rows[i]=row.map((v,k)=>mod(v-row[col]*rows[at][k],p));
    }
    pivots.push(col);
  }
  return {pivots,rows};
}

function possible(rows,p) {
  const r=reduce(rows,6,p);
  return r.rows.slice(r.pivots.length).every(row=>row[6]===0);
}

function* directions(rows,dimension,p) {
  const {rows:r,pivots}=reduce(rows,dimension,p);
  const free=Array.from({length:dimension},(_,i)=>i).filter(i=>!pivots.includes(i));
  for(let phase=1;phase<p**free.length;phase++){
    const vector=Array(dimension).fill(0);
    let q=phase;
    for(const j of free) {vector[j]=q%p;q=Math.floor(q/p);}
    if(free.map(j=>vector[j]).find(n=>n!==0)!==1) continue;
    for(const [i,j] of pivots.entries())
      vector[j]=mod(-free.reduce((s,k)=>s+r[i][k]*vector[k],0),p);
    yield vector;
  }
}

function twoAdicNoDirection(tests,basis,swapOffset) {
  let limit=1;
  for(const {slope,H,square} of tests){
    const lin=[...slope,...H.flat()].reduce(gcd,0n);
    if(lin===0n||square.flat().every(n=>n===0n)) continue;
    let value=lin;
    let v=0;
    while(value%2n===0n){v++;value/=2n;}
    limit=Math.max(limit,v+1);
  }
  const projections=basis.map(b=>dotBig(b,oddRow.map(BigInt)));
  for(let v=0;v<=limit;v++) {
    const power=2n**BigInt(v);
    const normalized=tests.flatMap(({slope,H,square})=>{
      const k=[...slope,...H.flat(),...square.flat().map(n=>power*n)].reduce(gcd,0n);
      return k===0n?[]:[{
        lin:slope.map(n=>field(n/k,2)),
        mat:H.map(row=>row.map(n=>field(n/k,2))),
        sq:square.map(row=>row.map(n=>field(power*n/k,2))),
      }];
    });
    for(const d of directions([],basis.length,2)) {
      const system=normalized.map(({lin,mat,sq})=>{
        const rhs=dot(d,lin)+sq.reduce((s,row,i)=>s+d[i]*dot(row,d),0);
        return [...mat[0].map((_,j)=>mat.reduce((s,row,i)=>s+d[i]*row[j],0)%2),rhs%2];
      });
      if(swapOffset!==null) system.push([...alternating.map(n=>mod(n,2)),
        field(-swapOffset-power*dotBig(projections,d.map(BigInt)),2)]);
      if(possible(system,2)) return false;
    }
  }
  return true;
}

function oddPrimeNoDirection(tests,basis,phase,p,swapOffset) {
  const BB=basis.map(row=>row.map(n=>field(n,p)));
  const units=unitLiftRows(phase,12,p).map(row=>BB.map(v=>mod(dot(v,row),p)));
  const normalized=tests.flatMap(({slope,H})=>{
    const k=[...slope.map(n=>2n*n),...H.flat()].reduce(gcd,0n);
    return k===0n?[]:[{lin:slope.map(n=>field(2n*n/k,p)), mat:H.map(row=>row.map(n=>field(n/k,p)))}];
  });
  for(const d of directions(units,basis.length,p)) {
    const system=normalized.map(({lin,mat})=>[
      ...mat[0].map((_,j)=>mat.reduce((s,row,i)=>s+d[i]*row[j],0)%p),mod(-dot(d,lin),p)]);
    if(swapOffset!==null) system.push([...alternating.map(n=>mod(n,p)),field(-2n*swapOffset,p)]);
    if(possible(system,p)) return false;
  }
  return true;
}

export function highPhaseDirectionModes(phase) {
  const {palindromic,swapped}=highPhaseFlags(phase);
  const forms=signedLinearForms(phase);
  const invariants=quadratics(phase);
  const centreIsEnough=phase.every(e=>e>=9)||phase.every(e=>e%2===0);
  const outcome=[];
  for(const swap of swapped?[false,true]:[false]){
    const linear=swap?forms:[...forms,oddRow];
    const kernel=integralKernel(linear.map(line=>line.map(BigInt)),6);
    if(kernel.length===0) {outcome.push('affine');continue;}
    if(centreIsEnough&&kernel.every(d=>d[1]+d[4]===0n)) {outcome.push('center');continue;}
    if(palindromic){outcome.push('palindromic');continue;}
    const tested=invariants.map(poly=>projected(poly,kernel));
    const swapOffset=swap?BigInt(dot(phase,alternating))/12n:null;
    if(twoAdicNoDirection(tested,kernel,swapOffset)) {outcome.push('2');continue;}
    const p=[3,5,7,13].find(p=>oddPrimeNoDirection(tested,kernel,phase,p,swapOffset));
    outcome.push(p?String(p):'open');
  }
  return outcome;
}

function main() {
const inputs=readHighPhaseFiles(process.argv.slice(2),'rank');
verifyQuadratic();
for(const {path,candidates} of inputs) {
  const stats={types:0,closed:0,remaining:0,modes:{}};
  for(const {phase,palindromic,swapped} of candidates) {
    stats.types++;
    const modes=highPhaseDirectionModes(phase);
    for(const mode of modes) stats.modes[mode]=(stats.modes[mode]??0)+1;
    if(modes.some(s=>s==='open'||s==='palindromic')) {
      stats.remaining++;
      if(process.env.SIX_SPINE_RESIDUALS) console.log(JSON.stringify({phase,palindromic,swapped,modes}));
    } else stats.closed++;
  }
  console.log(JSON.stringify({path,...stats}));
}
}
if(process.argv[1]&&pathToFileURL(process.argv[1]).href===import.meta.url) main();
