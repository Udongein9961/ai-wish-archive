import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import { integerLattice, normalizedJet, quadraticCoefficients, rationalSystem, roots, signedJet,
  varianceDifference, varianceDistance } from './check-four-long-spine.mjs';
import { affinePairUnitLiftingPrime, unitLiftingPrime } from './leaf-exponent-lifting.mjs';
import { chartLiftingObstruction } from './leaf-exponent-chart-lifting.mjs';
import { refineQuadraticChart } from './quadratic-affine-refinement.mjs';
import { cubicQuadraticJet } from './cubic-quadratic-jet.mjs';
import { equalForms } from './check-five-spine-low-degree.mjs';
import { coefficientsThrough, fieldThirteen, wordsThrough } from './six-spine-coefficient-data.mjs';
import { leadingExceptionalWeight, omegaBoundaryJet } from './six-spine-omega-boundaries.mjs';
import { signedFourthAffineConsequences } from './six-spine-signed-higher-jet.mjs';
import { addEquation, gcd, primitive, substitute } from './verify-seven-mark-energy.mjs';

const step = 6, degree = 9;
const residue = (n, m) => (n%m+m)%m;
const sum = (a,b) => a+b;
const opts = process.argv.slice(2);
const coefficient = opts[0] === undefined || opts[0]==='all' ? undefined :
  ['multiple','high'].includes(opts[0]) ? opts[0] : Number(opts[0]);
const totalResidue = opts[1] === undefined || opts[1]==='all' ? undefined : Number(opts[1]);
const threeWeightFilter=opts[2];
const boundaryFilter=opts[3];
assert(threeWeightFilter===undefined||coefficient===2&&/^(?:[0-9]|10)\+?$/.test(threeWeightFilter));
assert(boundaryFilter===undefined||threeWeightFilter==='0'&&
  ['visible4','zero4','zero4odd','zero4even','zero4even-four','no4-five-end',
    'no4-five-even-visible','no4-five-even-zero','no5-six-visible','no5-six-zero'].includes(boundaryFilter));
const touchFour=boundaryFilter==='zero4even-four';
const fiveEndpoint=boundaryFilter==='no4-five-end';
const fifthVisible=boundaryFilter==='no4-five-even-visible';
const touchFive=boundaryFilter==='no4-five-even-zero';
const sixthVisible=boundaryFilter==='no5-six-visible';
const touchSix=boundaryFilter==='no5-six-zero';
const distinctFive=fiveEndpoint||fifthVisible||touchFive;
const distinctSix=sixthVisible||touchSix;
const cutoff=distinctSix?7:distinctFive?6:5;
const lateBoundary=fifthVisible||touchFive?5:distinctSix?6:null;
const threeWeightThreshold=parseInt(threeWeightFilter??'0',10);
const threeWeight=x=>x.reduce((s,e,i)=>s+(e===3?(i===0||i===5?1:2):0),0);
const fourthWeightParity=x=>Number((x[0]===4)!==(x[5]===4));
assert(coefficient === undefined || ['multiple','high'].includes(coefficient) ||
  Number.isInteger(coefficient) && coefficient >= 2);
assert(totalResidue === undefined || Number.isInteger(totalResidue) && 0<=totalResidue && totalResidue<6);

const fieldPoints = [[7,2],[7,3],[7,4],[7,5],[8,2],[8,3],[9,2],[9,4],[9,5],[9,6],
  [27,4],[27,8],[27,9],[27,13],[49,44]];
const fieldTables = fieldPoints.map(([m,q])=>{
  const colors = Array.from({length:4},(_,i)=>q**i%m), total = colors.reduce(sum);
  const factors = colors.map(c=>(total-c)%m);
  assert(factors.every(f=>BigInt(f)**6n%BigInt(m)===1n || BigInt(f)**5n%BigInt(m)===0n));
  return Array.from({length:cutoff+step},(_,e)=>colors.map((c,i)=>
    Number(BigInt(c)*BigInt(factors[i])**BigInt(e)%BigInt(m))));
});
function fieldFingerprint(x) {
  return fieldTables.map((table,i)=>{
    const m=fieldPoints[i][0];
    let state=table[x[0]];
    for (const e of x.slice(1)) {
      const previous=state, total=previous.reduce(sum);
      state=table[e].map((v,c)=>v*(total-previous[c])%m);
    }
    return state.reduce(sum)%m;
  });
}
const extraPhasePoints=[[37,6],[25,7],[16,3],[16,5],[16,7]];
const extraPhaseTables=extraPhasePoints.map(([m,q])=>{
  const colors=Array.from({length:4},(_,i)=>q**i%m), total=colors.reduce(sum);
  const factors=colors.map(c=>(total-c)%m);
  assert(factors.every(f=>BigInt(f)**12n%BigInt(m)===1n||BigInt(f)**5n%BigInt(m)===0n));
  return Array.from({length:13},(_,e)=>colors.map((c,i)=>Number(
    BigInt(c)*BigInt(factors[i])**BigInt(e+4)%BigInt(m))));
});
function phaseFingerprint(x) {
  let fingerprint=fieldThirteen(x).reduce((n,c)=>n*13+c,0);
  for(const [j,[m,q]] of extraPhasePoints.entries()){
    const table=extraPhaseTables[j], colors=Array.from({length:4},(_,i)=>q**i%m);
    const total=colors.reduce(sum);
    let state;
    for(const e of x){
      const previous=state, s=state?.reduce(sum)??0;
      const local=e>=5?table[1+(e-5)%12]:colors.map(c=>c*((total-c)%m)**e%m);
      state=local.map((w,c)=>w*(previous?s-previous[c]:1)%m);
    }
    fingerprint=fingerprint*m+state.reduce(sum)%m;
  }
  assert(Number.isSafeInteger(fingerprint));
  return fingerprint;
}

function* representatives(prefix=[]) {
  if (prefix.length===6) {
    const i=prefix.findIndex((e,j)=>e!==prefix[5-j]);
    if (i<0 || prefix[i]<prefix[5-i]) yield prefix;
    return;
  }
  for (let e=2;e<cutoff+step;e++) yield* representatives([...prefix,e]);
}
const stencils=new Map();
function stencil(x) {
  const low=x.map(e=>Math.min(e,cutoff)), key=low.join();
  if (!stencils.has(key)) {
    const words=wordsThrough(low,degree+2);
    assert(words.every(({word})=>word.every((c,i)=>c!==0||low[i]<cutoff)));
    stencils.set(key,words);
  }
  return stencils.get(key);
}
function affine(x, words) {
  const X=x.map(BigInt), cubic=normalizedJet(x).flat(), signed=signedJet(X,roots[0]);
  const low=coefficientsThrough(words,X,degree+2);
  return {low,cubic,signed,coordinates:[X.reduce(sum),low[10],...cubic.slice(4),...signed.slice(2,4)]};
}
function columns(p) {
  return p.columns??=[p.affine,p.x.flatMap((e,i)=>e<cutoff?[]:
    [affine(p.x.with(i,e+step),p.words).coordinates.map((v,j)=>v-p.affine[j])])];
}
const value=(row,params)=>params.reduce((a,b,i)=>a+b*row[i+1],row[0]);
function compose(row,{basis,dimension}) {
  const out=Array(dimension+1).fill(0n);
  out[0]=row[0];
  for (const [i,b] of basis.entries()) for (let j=0;j<=dimension;j++) out[j]+=row[i+1]*b[j];
  return out;
}
function forms(x, chart, offset) {
  return [x.map(e=>{
    const result=e<cutoff?Array(chart.dimension+1).fill(0n):chart.basis[offset++].map(v=>v*BigInt(step));
    result[0]+=BigInt(e);
    return result;
  }),offset];
}

function paritySignatures(p) {
  if (p.paritySignatures) return p.paritySignatures;
  const indices=p.x.flatMap((e,i)=>e>=cutoff?[i]:[]), out=new Set();
  for (let mask=0;mask<2**indices.length;mask++) {
    const x=p.x.slice();
    for (const [j,i] of indices.entries()) if (mask>>j&1) x[i]+=step;
    out.add(phaseFingerprint(x));
  }
  return p.paritySignatures=out;
}
function compatiblePhase(p,q) {
  if (p===q) return true;
  const A=paritySignatures(p),B=paritySignatures(q);
  return [...A].some(key=>B.has(key));
}
const align=(x,y)=>equalForms(x,y)||equalForms(x,y.toReversed());
function phaseRep(x,p) {
  return x.map((row,i)=>p.free[i]?p.x[i]+Number(residue(row[0]-BigInt(p.x[i]),12n)):p.x[i]);
}
function lift(p,x,y) {
  const left=phaseRep(x,p);
  return affinePairUnitLiftingPrime(left,x,y)||affinePairUnitLiftingPrime(left,x,y.toReversed());
}
function impose(x,y,equations) {
  const dimension=x[0].length-1;
  if (!equations.length) return [x,y];
  let rows=[];
  for (const equation of equations) {
    if (substitute(rows,equation,1n).exponent.every(v=>v===0n)) continue;
    rows=addEquation(rows,equation);
    if(!rows) return null;
  }
  const h=integerLattice(rows,dimension);
  return h?[x.map(r=>compose(r,h)),y.map(r=>compose(r,h))]:null;
}
function signedChart(x,y,dim) {
  const f=t=>{
    const a=signedJet(x.map(r=>value(r,t)),roots[1]), b=signedJet(y.map(r=>value(r,t)),roots[1]);
    return a.slice(0,4).map((v,i)=>v-b[i]);
  };
  const zero=Array(dim).fill(0n), origin=f(zero);
  if(origin[0]!==0n||origin[1]!==0n) return null;
  const shifts=zero.map((_,i)=>f(zero.with(i,1n)));
  return impose(x,y,[2,3].map(i=>[origin[i],...shifts.map(v=>v[i]-origin[i])]));
}

const stats={types:0,keys:0,compared:0,parityPre:0,int:0,identity:0,lifted:0,initialClosed:0,
  parity:0,field13:0,signed:0,refined:0,stronger:0,alternating:0,known:0,directional:0,thirds:0,
  omegaBoundary:0,omegaHigh:0,fourthOrder:0,remaining:0,directChecks:0};
const outcomes={};
const openTypes={};
const openPhases={};
const buckets=new Map(), firsts={};
for (const x of representatives()) {
  if (totalResidue!==undefined&&x.reduce(sum)%6!==totalResidue) continue;
  if(distinctFive&&(x.includes(4)||((x[0]===5)!==(x[5]===5))!==fiveEndpoint))continue;
  if(distinctSix&&x.some(e=>e<6))continue;
  if(threeWeightFilter!==undefined&&(threeWeightFilter.endsWith('+')?
    threeWeight(x)<threeWeightThreshold:threeWeight(x)!==threeWeightThreshold)) continue;
  const words=stencil(x), lead=words.filter(w=>w.weight===degree).length;
  assert(lead>=2&&words.every(w=>w.weight>=degree));
  if (coefficient==='multiple' ? lead===2 : coefficient==='high' ? lead<7 :
      coefficient!==undefined&&lead!==coefficient) continue;
  const {low,cubic,signed,coordinates}=affine(x,words);
  const three=threeWeight(x);
  if(lead===2) assert.equal(low[10]-coordinates[0]-10n,BigInt(three));
  const fourth=lead===2&&three===0?leadingExceptionalWeight(x,4):[];
  if(boundaryFilter!==undefined&&fourth.some(c=>c!==0n)!==(boundaryFilter==='visible4'))continue;
  if(boundaryFilter==='zero4odd'&&fourthWeightParity(x)!==1||
      (boundaryFilter==='zero4even'||touchFour)&&fourthWeightParity(x)!==0)continue;
  const later=lateBoundary===null?[]:leadingExceptionalWeight(x,lateBoundary);
  if(lateBoundary!==null&&later.some(c=>c!==0n)!==(fifthVisible||sixthVisible))continue;
  const key=[lead,low[11]%3n,residue(varianceDistance(x.map(BigInt),6),12n),
    ...cubic.slice(0,4),...signed.slice(0,2),...coordinates.map(v=>residue(v,6n)),...fieldFingerprint(x),...fourth,...later].join();
  const bucket=buckets.get(key)??[];
  bucket.push({x,words,affine:coordinates,free:x.map(e=>e>=cutoff),lead});
  buckets.set(key,bucket);
  stats.types++;
  firsts[lead]=(firsts[lead]??0)+1;
}
stats.keys=buckets.size;
const triangular=n=>n*(n+1)/2;
const touched=touchFour?4:touchFive?5:touchSix?6:null;
const pairs=[...buckets.values()].reduce((a,b)=>a+triangular(b.length)-
  (touched===null?0:triangular(b.filter(p=>!p.x.includes(touched)).length)),0);
const targetTypes=touched===null?stats.types:[...buckets.values()].reduce((n,b)=>
  n+b.filter(p=>p.x.includes(touched)).length,0);
console.log(JSON.stringify({firsts,types:stats.types,targetTypes,keys:stats.keys,pairs}));

function quadratics(p,e,signedI,hasFifth) {
  const c=p.lead===2?[]:fastCubic(p,e,4);
  const d=hasFifth?fastCubic(p,e,5):[];
  return [coefficientsThrough(p.words,e,11)[11],...c,...d,...signedJet(e,roots[0]).slice(4),
    ...(signedI?signedJet(e,roots[1]).slice(4):[])];
}
function cubicCancels(a,b,x,y) {
  const d=x[0].length-1;
  const load=(terms,forms)=>terms.filter(w=>w.weight===degree).map(({word})=>
    Array.from({length:d},(_,i)=>word.reduce((v,c,j)=>v+(c===1?0n:forms[j][i+1]),0n)));
  const A=load(a,x), B=load(b,y);
  for(let i=0;i<d;i++) for(let j=i;j<d;j++) for(let k=j;k<d;k++) {
    const at=rows=>rows.reduce((v,r)=>v+r[i]*r[j]*r[k],0n);
    if(at(A)!==at(B)) return false;
  }
  return true;
}
const highPureStencil=wordsThrough(Array(6).fill(7),13).filter(w=>w.weight>=10);
const kappa=e=>2n*(e[1]+e[4])+e[2]+e[3];
function comparisonInvariants(p,q,u,v,signedI,hasFifth) {
  const a=quadratics(p,u,signedI,hasFifth),b=quadratics(q,v,signedI,hasFifth);
  return [varianceDifference(u,v),...a.map((e,i)=>e-b[i])];
}
function refine(p,q,x,y,signedI=false,extra=false,derived) {
  const a12=extra?wordsThrough(p.x,12):null, b12=extra?wordsThrough(q.x,12):null;
  const stable=(words,a)=>words.every(({word})=>word.every((c,i)=>c!==0||!a.free[i]));
  const has12=a12&&stable(a12,p)&&stable(b12,q)&&cubicCancels(a12,b12,x,y);
  const has13=has12&&p.lead===2&&p.x.every(r=>r>=7)&&q.x.every(r=>r>=7);
  const hasFifth=[p,q].every(t=>t.x.every((r,i)=>r!==5||!t.free[i]));
  if(has13) assert(x[0].every((_,j)=>kappa(x.map(row=>row[j]))===kappa(y.map(row=>row[j]))));
  const result=refineQuadraticChart(x,y,{
    lowerLeft:p.x, lowerRight:q.x,
    invariantDifference:(u,v)=>{
      const equations=comparisonInvariants(p,q,u,v,signedI,hasFifth);
      if (has12) {
        const d12=coefficientsThrough(a12,u,12)[12]-coefficientsThrough(b12,v,12)[12];
        equations.push(d12);
        if(has13) {
          const d13=coefficientsThrough(highPureStencil,u,13)[13]-
            coefficientsThrough(highPureStencil,v,13)[13];
          equations.push(2n*d13-kappa(u)*d12);
        }
      }
      if(derived) equations.push(...derived(u,v,equations));
      return equations;
    },
    extraObstruction:signedI?(a,b,polys)=>Boolean(lift(p,a,b)||extra&&chartLiftingObstruction(a,b,12,polys,{
      nonunitLower:[p.x,q.x],primes:[13,7,5,3],
    })):undefined,
  });
  for (const [reason,n] of Object.entries(result.outcomes)) outcomes[reason]=(outcomes[reason]??0)+n;
  return result;
}
function tighterType(p,rows) {
  const representative=p.x.map((e,i)=>p.free[i]?
    e+Number(residue(rows[i][0]-BigInt(e),12n)):e);
  if(representative.some((e,i)=>rows[i].slice(1).every(v=>v===0n)&&rows[i][0]<BigInt(e))) return null;
  const fixed=representative.map((e,i)=>p.free[i]&&rows[i].slice(1).every(v=>v===0n)&&rows[i][0]<=16n?
    Number(rows[i][0]):e);
  return {x:fixed,words:p.words,lead:p.lead,free:p.free.map((b,i)=>b&&
    (rows[i].slice(1).some(v=>v!==0n)||rows[i][0]>16n))};
}
function reported(p,q,x,y) {
  stats.remaining++;
  const classify=a=>a.x.map((e,i)=>e<7?(a.free[i]?e+'+':String(e)):(e%2?'odd':'even')).join(',');
  const type=[classify(p),classify(q)].sort().join(' / ');
  openTypes[type]=(openTypes[type]??0)+1;
  const phase=rows=>rows.map(r=>residue(r[0],4n)).join();
  const phasePair=[phase(x),phase(y)].sort().join(' / ');
  openPhases[phasePair]=(openPhases[phasePair]??0)+1;
  if(stats.remaining<=8||process.env.SIX_SPINE_RESIDUALS) console.log(JSON.stringify({left:p.x,right:q.x,x,y},
    (_,v)=>typeof v==='bigint'?v.toString():v));
}
function endpointTwoDeterminant(p,q,x,y) {
  const source=[p,q].map((s,i)=>{
    const direct=s.x[0]===2;
    return {e:direct?s.x:s.x.toReversed(), free:direct?s.free:s.free.toReversed(),
      rows:direct?[x,y][i]:[x,y][i].toReversed()};
  });
  if(source.some(({e,free})=>e[0]!==2||e.slice(1).some((n,i)=>n<5||n===5&&free[i+1]))) return false;
  const correction=({e})=>[0,2,3,2,3,1].reduce((a,b,i)=>a+(e[i]===5?b:0),0);
  if(correction(source[0])!==correction(source[1])) return false;
  const [left,right]=source.map(({rows})=>rows);
  if(source.every(({e})=>e.slice(1).every(n=>n>=7))) {
    const bSum=left[1][0]+right[1][0],cSum=left[2][0]+right[2][0];
    if(bSum%2n===0n||cSum%2n!==0n) return true;
  }
  const rows=left[0].map((_,i)=>{
    const [a,b,c,d,e,f]=left.map(r=>r[i]), bet=b+right[1][i], cet=c+right[2][i];
    const A=a+c+e,B=b+d+f,K=d-c+2n*b, one=BigInt(i===0);
    return [bet-K-2n*one,78n*bet-39n*cet-46n*one+9n*A+24n*B-78n*K,
      -39n*bet+45n*cet+70n*one-27n*A-18n*B+45n*K];
  });
  const [C,L,M]=rows[0], constant=3n*L-2n*C*M;
  let divisor=0n;
  for(let i=1;i<rows.length;i++){
    const [c,l,m]=rows[i];
    divisor=gcd(divisor,3n*l-2n*(C*m+M*c));
    divisor=gcd(divisor,-2n*c*m);
    for(let j=i+1;j<rows.length;j++) divisor=gcd(divisor,-2n*(c*rows[j][2]+m*rows[j][0]));
  }
  return divisor===0n?constant!==0n:constant%divisor!==0n;
}
function secondTwoPhases(p,q){
  const X=p.x[1]===2?p.x:p.x.toReversed(),Y=q.x[1]===2?q.x:q.x.toReversed();
  const phasesOk=[X,Y].every(e=>e[1]===2&&e.every((n,i)=>i===1||n>=5)&&
    (e[2]+e[4]-e[3]-e[5])%6===0);
  return phasesOk&&(X[2]+X[4]-Y[2]-Y[4])%6===0;
}
function secondTwoRecognition(p,q) {
  if(!secondTwoPhases(p,q)) return false;
  const types=[p,q].map(t=>t.x[1]===2?t:{x:t.x.toReversed(),free:t.free.toReversed()});
  if(types.some(t=>t.x.some((e,i)=>e===5&&t.free[i]))) return false;
  const correction=t=>[1,0,2,4,4,2].reduce((s,n,i)=>s+(t.x[i]===5?n:0),0);
  if(correction(types[0])!==correction(types[1])) return false;
  const [a,_,c,d,e,f]=types[0].x;
  if((a+c+e-2-d-f)%3!==0) return false;
  return a%3===1 || a%3===2&&residue(d-c,3)!==1;
}
function threeEndpointPhase(p,q,x,y){
  const options=[[p,x],[q,y]].map(([type,rows])=>type.x[0]===3?
    [type.x,rows]:[type.x.toReversed(),rows.toReversed()]);
  if(options.some(([leaves,rows])=>leaves[0]!==3||leaves.slice(1).some(e=>e<6)||
      rows.some(r=>r.slice(1).some(c=>c%4n!==0n)))) return false;
  const [a,b]=options.map(([,rows])=>rows.map(r=>residue(r[0],4n)).join());
  return a===b&&['3,0,0,0,0,3','3,2,2,2,2,3'].includes(a);
}
function determinantNeverZero(a,b,c,d) {
  const constant=a[0]*d[0]-b[0]*c[0];
  let divisor=0n;
  for(let i=1;i<a.length;i++) {
    divisor=gcd(divisor,a[0]*d[i]+a[i]*d[0]-b[0]*c[i]-b[i]*c[0]);
    divisor=gcd(divisor,a[i]*d[i]-b[i]*c[i]);
    for(let j=i+1;j<a.length;j++){
      divisor=gcd(divisor,a[i]*d[j]+a[j]*d[i]-b[i]*c[j]-b[j]*c[i]);
    }
  }
  return divisor===0n?constant!==0n:constant%divisor!==0n;
}
function boundaryEndpointBoards(p,q,x,y) {
  const endpoint=Math.min(...p.x,...q.x);
  if(endpoint<4||endpoint>6)return null;
  const boards=[[p,x],[q,y]].map(([type,rows])=>type.x[0]===endpoint?
    [type.x,rows]:[type.x.toReversed(),rows.toReversed()]);
  if(boards.some(([leaves,rows])=>leaves[0]!==endpoint||leaves.slice(1).some(e=>e<(endpoint===4?6:7))||
      rows[0][0]!==BigInt(endpoint)||rows[0].slice(1).some(n=>n!==0n)||
      rows.some(row=>row.slice(1).some(n=>n%4n!==0n)))) return null;
  const [[,left],[,right]]=boards;
  if(left.some((row,i)=>(row[0]-right[i][0])%4n!==0n))return null;
  const common=e=>[e[0]+e[2]+e[4],e[1]+e[3]+e[5],2n*(e[1]+e[4])+e[2]+e[3]];
  if(left[0].some((_,i)=>common(left.map(row=>row[i])).some((n,j)=>n!==common(right.map(row=>row[i]))[j])))return null;
  return {endpoint,left,right,revLeft:p.x[0]!==endpoint,revRight:q.x[0]!==endpoint,
    useThirteen:boards.every(([e])=>e.slice(1).every(n=>n>=7))};
}
const boundaryEndWords=new Map([4,5,6].map(e=>[e,wordsThrough([e,7,7,7,7,7],13)]));
function boundaryEndpointPolar(l,r,useThirteen) {
  const H=[0n,0n,-4n,-4n,4n,4n],Z=[0n,4n,4n,-4n,-4n,0n];
  const facts=e=>{
    const z=e[2]-e[3],h=e[1]+e[4],center=z*z-4n*h;
    const out=[center,varianceDistance(e,6),signedJet(e,roots[0])[4],...signedJet(e,roots[1]).slice(4)];
    if(useThirteen) out.push(4n*coefficientsThrough(boundaryEndWords.get(Number(e[0])),e,13)[13]-kappa(e)*center);
    return out;
  };
  const L=facts(l),R=facts(r);
  const columns=[H,Z].map(shift=>{
    const l1=facts(l.map((n,i)=>n+shift[i]));
    const l2=facts(l.map((n,i)=>n+2n*shift[i]));
    const r1=facts(r.map((n,i)=>n+shift[i]));
    return L.map((n,i)=>3n*l1[i]-2n*n-l2[i]+r1[i]-R[i]);
  });
  return L.map((_,i)=>columns.map(c=>c[i]));
}
function boundaryEndpointDirection(p,q,x,y) {
  const info=boundaryEndpointBoards(p,q,x,y);
  if(!info)return false;
  const {endpoint,left,right,useThirteen}=info;
  const phase=left.map(row=>residue(row[0],4n)).join();
  if(endpoint===6&&useThirteen&&['2,3,2,2,3,2','2,1,2,2,1,2'].includes(phase))return true;
  if(endpoint===5&&useThirteen&&phase==='1,2,2,2,2,1')return true;
  if(endpoint===4&&useThirteen&&['0,3,3,3,3,0','0,1,0,0,1,0','0,0,3,3,0,0','0,1,2,2,1,0','0,3,1,1,3,0'].includes(phase))return true;
  if(endpoint===4&&useThirteen&&phase==='0,3,0,0,3,0'){
    const det=left[0].map((_,i)=>{
      const [a,b,c,d,e,f]=left.map(row=>row[i]);
      return 216n*(a+c+e)-23n*(b+d+f)-97n*(2n*(b+e)+c+d)+(i===0?2645n:0n);
    });
    const divisor=det.slice(1).reduce(gcd,0n);
    if(divisor===0n?det[0]!==0n:det[0]%divisor!==0n)return true;
  }
  const at=t=>boundaryEndpointPolar(left.map(row=>value(row,t)),right.map(row=>value(row,t)),useThirteen);
  const zero=left[0].slice(1).map(()=>0n),base=at(zero);
  const increments=zero.map((_,i)=>at(zero.with(i,1n)));
  const rows=base.map((row,i)=>row.map((n,j)=>[n,...increments.map(a=>a[i][j]-n)]));
  const test=zero.map((_,i)=>2n*BigInt(i+1));
  assert.deepEqual(at(test),rows.map(r=>r.map(a=>value(a,test))));
  for(const [i,[A,B]] of rows.entries()) for(const [C,D] of rows.slice(i+1)){
    if(determinantNeverZero(A,B,C,D))return true;
  }
  return false;
}
function recognized(p,q,x,y) {
  if([p,q].some(t=>t.x.every(e=>e>=7&&e%2===1))) return true;
  if(p.lead===3&&endpointTwoDeterminant(p,q,x,y)) return true;
  if(p.lead===4&&secondTwoRecognition(p,q)) return true;
  if(p.lead===2&&threeEndpointPhase(p,q,x,y)) return true;
  if(p.lead===2&&boundaryEndpointDirection(p,q,x,y)) return true;
  const bothAtLeast=k=>[p,q].every(t=>t.x.every(e=>e>=k));
  const center=x=>x[2].map((e,i)=>e-x[3][i]);
  if(bothAtLeast(9)) {
    const a=center(x),b=center(y);
    if(a.every((e,i)=>e===b[i])||a.every((e,i)=>e===-b[i])) return true;
  }
  if(bothAtLeast(7)&&[x,y].every(a=>{
    const z=center(a);
    return -1n<=z[0]&&z[0]<=1n&&z.slice(1).every(v=>v===0n);
  })) return true;
  if(p.lead===2&&bothAtLeast(7)&&[...x,...y].every(r=>r.slice(1).every(c=>c%12n===0n))) {
    const phase=x=>x.map(r=>residue(r[0],12n)).join();
    const value=phase(x);
    if(value===phase(y)&&['11,11,0,11,10,0','5,5,6,5,4,0'].includes(value)) return true;
  }
  if([p,q].every(t=>t.x.every(e=>e>=10&&e%2===0))&&x[0].slice(1).every((_,j)=>
      x.every(row=>row[j+1]%4n===0n))) {
    if(x.reduce((t,r)=>t+r[0],0n)%4n===0n&&(x[2][0]-x[3][0])%4n===0n) return true;
    if(x[0].every((_,i)=>alternating(x.map(r=>r[i]))===0n)) return true;
  }
  return false;
}
function omegaSixBoundary(type) {
  assert(type.x.every((n,i)=>n!==6||!type.free[i]));
  return leadingExceptionalWeight(type.x,6).join();
}
function fourthLiftNumerator(words,e) {
  let result=0n;
  for(const {word,weight} of words) if(weight===9) {
    const totals=[0n,0n,0n,0n];
    for(const [i,c] of word.entries()) totals[c]+=e[i];
    const [u,g,h]=[totals[0]+totals[3],totals[1],totals[2]];
    const L=u+h, D=2n*g+u-h;
    result+=6n*(-2n*g+u-5n*h)+8n*L*(3n*g-2n*u+4n*h)+3n*D*D+6n*L*L*D+L**4n;
  }
  return result;
}
function cubicConsequences(p,q,x,y) {
  const dimension=x[0].length-1, widths=[...x,...y];
  const monomials=[], index=new Map();
  for(let i=0;i<dimension;i++) for(let j=i;j<dimension;j++) for(let k=j;k<dimension;k++) {
    index.set([i,j,k].join(),monomials.length);
    monomials.push([i,j,k]);
  }
  const raw=[];
  for(const degree of [12,13]){
    const a=wordsThrough(p.x,degree),b=wordsThrough(q.x,degree);
    const stable=(words,a)=>words.every(({word})=>word.every((c,i)=>c!==0||!a.free[i]));
    if(!stable(a,p)||!stable(b,q)) continue;
    const loads=(terms,forms,weight)=>terms.filter(w=>w.weight===weight).map(({word})=>{
      const byColor=[0,1,2,3].map(c=>forms[0].map((_,i)=>word.reduce((s,d,j)=>s+(c===d?forms[j][i]:0n),0n)));
      const [u,g,h]=[byColor[0].map((n,i)=>n+byColor[3][i]),byColor[1],byColor[2]];
      return {L:u.map((n,i)=>n+h[i]),D:g.map((n,i)=>2n*n+u[i]-h[i])};
    });
    const left=loads(a,x,degree-3),right=loads(b,y,degree-3);
    const minL=degree===13?loads(a,x,9):[], minR=degree===13?loads(b,y,9):[];
    const moments=(terms,indices)=>terms.reduce((s,{L})=>s+
      indices.reduce((c,i)=>c*L[i+1],1n),0n);
    if(degree===13&&monomials.some(([i,j,k])=>Array.from({length:dimension-k},(_,n)=>k+n).some(l=>
      moments(minL,[i,j,k,l])!==moments(minR,[i,j,k,l])))) continue;
    const leading=monomials.map(([i,j,k])=>{
      const multiplicity=i===k?1n:i===j||j===k?3n:6n;
      const moment=moments(left,[i,j,k])-moments(right,[i,j,k]);
      if(degree===12) return multiplicity*moment;
      const minTerm=terms=>terms.reduce((s,{L,D})=>{
        const [a,b,c]=[L[i+1],L[j+1],L[k+1]];
        return s+4n*L[0]*a*b*c+2n*(a*b*D[k+1]+a*c*D[j+1]+b*c*D[i+1]);
      },0n);
      return multiplicity*(4n*moment+minTerm(minL)-minTerm(minR));
    });
    const multiple=degree===12?6n:24n;
    const coefficient=(words,e)=>multiple*coefficientsThrough(words,e,degree)[degree]+
      (degree===13?fourthLiftNumerator(words,e):0n);
    raw.push({leading,evaluate:(u,v)=>coefficient(a,u)-coefficient(b,v)});
  }
  if(raw.length===0) return null;
  const hasFifth=[p,q].every(t=>t.x.every((r,i)=>r!==5||!t.free[i]));
  const diagnostics=t=>comparisonInvariants(p,q,x.map(r=>value(r,t)),y.map(r=>value(r,t)),true,hasFifth);
  const zero=Array(dimension).fill(0n), base=diagnostics(zero);
  const units=zero.map((_,i)=>diagnostics(zero.with(i,1n)));
  const slopes=Array.from({length:base.length},()=>[]);
  for(let i=0;i<dimension;i++) for(let j=i;j<dimension;j++) {
    const w=diagnostics(i===j?zero.with(i,2n):zero.with(i,1n).with(j,1n));
    for(const [k,n] of w.entries()) {
      const coefficient=n+base[k]-units[i][k]-units[j][k];
      if(i===j) assert.equal(coefficient%2n,0n);
      if(coefficient!==0n) slopes[k].push([i,j,i===j?coefficient/2n:coefficient]);
    }
  }
  const tagged=slopes.length*widths.length+raw.length, pivot=[], recipes=[];
  function add(lead,tag) {
    let row=[...lead,...Array(tagged).fill(0n)];
    row[lead.length+tag]=1n;
    for(const [at,basis] of pivot) if(row[at]!==0n) {
      row=primitive(row.map((n,i)=>basis[at]*n-row[at]*basis[i]));
    }
    const at=row.findIndex((n,i)=>i<lead.length&&n!==0n);
    if(at>=0) {pivot.push([at,row]);return;}
    if(tag>=slopes.length*widths.length) recipes.push(row.slice(lead.length));
  }
  for(const [i,quadratic] of slopes.entries()) for(const [j,form] of widths.entries()){
    const leading=Array(monomials.length).fill(0n);
    for(const [a,b,c] of quadratic) for(let k=0;k<dimension;k++) {
      const at=index.get([a,b,k].sort((x,y)=>x-y).join());
      leading[at]+=c*form[k+1];
    }
    add(leading,i*widths.length+j);
  }
  for(const [i,c] of raw.entries()) add(c.leading,slopes.length*widths.length+i);
  if(recipes.length===0) return null;
  return (a,b,quadratics)=>{
    const e=[...a,...b], higher=raw.map(c=>c.evaluate(a,b));
    return recipes.map(r=>{
      let result=0n;
      for(const [i,v] of r.entries()) if(v!==0n) {
        result+=v*(i<slopes.length*widths.length?
          quadratics[Math.floor(i/widths.length)]*e[i%widths.length]:
          higher[i-slopes.length*widths.length]);
      }
      return result;
    });
  };
}
function saturatedDirections(columns,count) {
  const orthogonal=columns=>{
    let rows=[];
    for(const column of columns) {
      const equation=[0n,...column];
      if(substitute(rows,equation,1n).exponent.every(n=>n===0n)) continue;
      rows=addEquation(rows,equation);
      assert(rows);
    }
    const lattice=integerLattice(rows,count);
    return Array.from({length:lattice.dimension},(_,j)=>lattice.basis.map(row=>row[j+1]));
  };
  return orthogonal(orthogonal(columns));
}
function directionalProof(p,q,x,y) {
  const sites=p.x.flatMap((e,i)=>p.free[i]?[i]:[]);
  if(p.x.some((e,i)=>e!==q.x[i]||p.free[i]!==q.free[i])) return false;
  const columns=Array.from({length:x[0].length},(_,j)=>sites.map(i=>{
    const d=x[i][j]-y[i][j];
    assert.equal(d%12n,0n);
    return d/12n;
  }));
  const span=saturatedDirections(columns,sites.length);
  if(span.length===0) return true;
  const w12=wordsThrough(p.x,12);
  const sums=forms=>w12.filter(({weight})=>weight===9).map(({word})=>
    forms[0].map((_,i)=>word.reduce((s,c,j)=>s+(c===1?0n:forms[j][i]),0n)).join()).sort().join('|');
  const has12=w12.every(({word})=>word.every((c,i)=>c!==0||!p.free[i]))&&sums(x)===sums(y);
  const hasFifth=p.x.every((r,i)=>r!==5||!p.free[i]);
  function visits(u) {
    const e=p.x.map((n,i)=>BigInt(n)+(p.free[i]?12n*u[sites.indexOf(i)]:0n));
    const result=[varianceDistance(e,6),...quadratics(p,e,true,hasFifth)];
    if(has12) {
      const third=wordsThrough(p.x,9).filter(w=>w.weight===9).reduce((sum,{word})=>{
        const L=word.reduce((s,c,i)=>s+(c===1?0n:e[i]),0n);
        return sum+L*(L-1n)*(L-2n)/6n;
      },0n);
      result.push(coefficientsThrough(w12,e,12)[12]-third);
    }
    return result;
  }
  const outside=visits(Array(sites.length).fill(0n));
  const polys=quadraticCoefficients(u=>visits(u).map((n,j)=>n-outside[j]),sites.length);
  const basis=span.map(d=>[0n,...d]), dimensions=span.length;
  const tests=polys.map(poly=>{
    const slope=span.map(d=>d.reduce((s,n,i)=>s+n*poly[0][i+1],0n));
    const hessian=span.map(d=>sites.map((_,i)=>d.reduce((s,n,j)=>
      s+n*(i===j?2n:1n)*poly[Math.min(i,j)+1][Math.max(i,j)+1],0n)));
    const q=(d,f)=>d.reduce((s,n,i)=>s+f.slice(i).reduce((sum,m,j)=>
      sum+n*m*poly[i+1][i+j+1],0n),0n);
    const square=basis.map((d,i)=>basis.map((f,j)=>{
      if(i>j) return 0n;
      const a=d.slice(1),b=f.slice(1);
      return i===j?q(a,b):q(a,b)+q(b,a);
    }));
    return {slope,hessian,square};
  });
  function possible(mask,nu) {
    const v=span.map((_,i)=>BigInt(mask>>i&1));
    const rows=new Map(), power=1n<<BigInt(nu);
    for(const {slope,hessian,square} of tests) {
      const scale=[...slope,...hessian.flat(),...square.flat().map(n=>power*n)].reduce(gcd,0n);
      if(scale===0n) continue;
      let rhs=v.reduce((s,n,i)=>s+n*slope[i]+power*n*v.reduce((t,m,j)=>t+m*square[i][j],0n),0n);
      assert.equal(rhs%scale,0n);
      rhs=Number((rhs/scale)&1n);
      let row=sites.reduce((m,_,j)=>{
        const a=v.reduce((s,n,i)=>s+n*hessian[i][j],0n);
        assert.equal(a%scale,0n);
        return m+ (Number((a/scale)&1n)<<j);
      },0);
      while(row!==0){
        const p=row&-row, previous=rows.get(p);
        if(!previous){rows.set(p,[row,rhs]);break;}
        row^=previous[0]; rhs^=previous[1];
      }
      if(row===0&&rhs!==0) return false;
    }
    return true;
  }
  const upper=tests.reduce((large,{slope,hessian,square})=>{
    const linear=[...slope,...hessian.flat()].reduce(gcd,0n);
    if(linear===0n||square.flat().every(n=>n===0n)) return large;
    let twos=0;
    for(let n=linear;n%2n===0n;n/=2n) twos++;
    return Math.max(large,twos+1);
  },0);
  for(let mask=1;mask<2**dimensions;mask++) for(let nu=0;nu<=upper;nu++) {
    if(possible(mask,nu)) return false;
  }
  return true;
}
const thirdPointTables=[19,37].flatMap(m=>Array.from({length:(m-1)/2-1},(_,i)=>{
  const q=2+i, colors=Array.from({length:4},(_,i)=>q**i%m), total=colors.reduce(sum);
  return {m,table:Array.from({length:36},(_,i)=>colors.map(c=>
    Number(BigInt(c)*BigInt((total-c)%m)**BigInt(i+1)%BigInt(m))))};
}));
const positiveTailTables=[1,2,3].map(color=>{
  const degrees=[0,1,2,3].filter(c=>c!==color);
  const series=[Array.from({length:8},(_,i)=>Number(i===0))];
  for(let n=1;n<9;n++) series.push(series.at(-1).map((_,k)=>degrees.reduce((s,j)=>
    s+(series.at(-1)[k-j]??0),0)%3));
  return series;
});
const positiveTailCache=new Map();
function positiveTailFingerprint(leaves,limit){
  const digits=leaves.map(e=>e%9),key=[limit,...digits].join();
  if(positiveTailCache.has(key)) return positiveTailCache.get(key);
  let state;
  for(const exponent of digits){
    const previous=state;
    state=positiveTailTables.map((table,c)=>{
      const out=Array(limit+1).fill(0), factor=table[exponent], step=c+1;
      for(let n=step;n<=limit;n++){
        let v=0;
        for(let j=0;j<=Math.min(n-step,7);j++){
          const k=n-step-j;
          if(factor[j]===0) continue;
          const a=previous?previous.reduce((sum,term,i)=>sum+(i===c?0:term[k]),0):Number(k===0);
          v+=factor[j]*a;
        }
        out[n]=v%3;
      }
      return out;
    });
  }
  const result=Array.from({length:limit-13},(_,i)=>state.reduce((s,row)=>s+row[14+i],0)%3).join();
  positiveTailCache.set(key,result);
  return result;
}
function shiftedQuadratic(poly,digits,factor) {
  const at=[1n,...digits], rows=poly.map(row=>row.map(()=>0n));
  for(let i=0;i<poly.length;i++) for(let j=i;j<poly.length;j++) {
    const a=poly[i][j];
    if(a===0n) continue;
    rows[0][0]+=a*at[i]*at[j];
    if(i!==0) rows[0][i]+=factor*a*at[j];
    if(j!==0) rows[0][j]+=factor*a*at[i];
    if(i!==0) rows[i][j]+=factor*factor*a;
  }
  const divisor=rows.flat().reduce(gcd,0n);
  return divisor===0n?rows:rows.map(row=>row.map(v=>v/divisor));
}
function thirdsProof(p,q,x,y,polys) {
  const dimension=x[0].length-1;
  const limit=Math.min(16,6+Math.min(...p.x,...q.x));
  if(dimension>9) return false;
  const fast=e=>e.map(form=>form.map(v=>Number(residue(v-1n,36n)+1n)));
  const ax=fast(x),by=fast(y), cache=new Map();
  const fingerprint=e=>{
    const key=e.join();
    if(cache.has(key)) return cache.get(key);
    let result='';
    for(const {m,table} of thirdPointTables) {
      let state=table[e[0]-1];
      for(const v of e.slice(1)) {
        const previous=state, total=state.reduce(sum);
        state=table[v-1].map((n,i)=>n*(total-previous[i])%m);
      }
      result+=String.fromCharCode(32+state.reduce(sum)%m);
    }
    cache.set(key,result);
    return result;
  };
  const spans=[y,y.toReversed()].map(rows=>saturatedDirections(
    Array.from({length:dimension+1},(_,i)=>x.map((r,j)=>r[i]-rows[j][i])),6));
  const sites=Array.from({length:6},(_,i)=>i);
  const congruences=polys.map(p=>p.map(row=>row.map(n=>Number(residue(n,3n)))));
  for(let raw=0;raw<3**dimension;raw++){
    const params=Array(dimension+1).fill(1);
    for(let i=1,q=raw;i<=dimension;i++,q=Math.floor(q/3)) params[i]=q%3;
    if(congruences.some(p=>p.reduce((s,row,i)=>s+row.reduce((a,v,j)=>a+v*params[i]*params[j],0),0)%3!==0)) continue;
    const at=forms=>forms.map(row=>1+(row.reduce((s,c,i)=>s+c*params[i],0)-1)%36);
    const X=at(ax),Y=at(by);
    if(fingerprint(X)!==fingerprint(Y)) continue;
    if(limit>=14&&positiveTailFingerprint(X,limit)!==positiveTailFingerprint(Y,limit)) continue;
    let lifted=false;
    for(const [i,v] of [Y,Y.toReversed()].entries()) {
      if(X.some((e,j)=>e!==v[j])) continue;
      if(unitLiftingPrime(X,sites,36,spans[i],[37,19])) {lifted=true;break;}
    }
    if(lifted) continue;
    const digits=params.slice(1).map(BigInt);
    const shift=rows=>rows.map(row=>[value(row,digits),...row.slice(1).map(v=>3n*v)]);
    const affines=[shift(x),shift(y)], constraints=polys.map(p=>shiftedQuadratic(p,digits,3n));
    if(chartLiftingObstruction(...affines,36,constraints,{
      nonunitLower:[p.x,q.x],primes:[37,19],depth:2,branchBudget:80,lifts:1,
    })) continue;
    if(chartLiftingObstruction(...affines,36,constraints,{
      primes:[3],initialPrecision:3,depth:3,branchBudget:2400,lifts:6,
    })) continue;
    return false;
  }
  return true;
}
function omegaBoundaryDifference(p,q,u,v,order,first) {
  const X=omegaBoundaryJet(p.x,p.free,u,order,false),Y=omegaBoundaryJet(q.x,q.free,v,order,false);
  return X.slice(first).flatMap((row,i)=>row.map((n,j)=>n-Y[first+i][j]));
}
function omegaBoundaryChart(p,q,x,y,order) {
  const diff=t=>omegaBoundaryDifference(p,q,x.map(row=>value(row,t)),y.map(row=>value(row,t)),order,5);
  const zero=x[0].slice(1).map(()=>0n), base=diff(zero);
  const samples=zero.map((_,i)=>diff(zero.with(i,1n)));
  const equations=base.map((b,i)=>[b,...samples.map(v=>v[i]-b)]);
  const test=zero.map((_,i)=>2n*BigInt(i)+3n);
  assert.deepEqual(diff(test),equations.map(row=>value(row,test)));
  return impose(x,y,equations);
}
function terminalChart(p,q,{x,y,polys},polarTried=false) {
  if(recognized(p,q,x,y)){stats.known++;return;}
  const end=polarTried?null:boundaryEndpointBoards(p,q,x,y);
  if(end) {
    const minors=(u,v)=>{
      const r=boundaryEndpointPolar(end.revLeft?u.toReversed():u,end.revRight?v.toReversed():v,end.useThirteen);
      return r.flatMap(([a,b],i)=>r.slice(i+1).map(([c,d])=>a*d-b*c));
    };
    const result=refine(p,q,x,y,true,true,minors);
    if(result.proved) stats.known++;
    else for(const k of result.remainders) terminalChart(p,q,k,true);
    return;
  }
  if(directionalProof(p,q,x,y)){stats.directional++;return;}
  if(thirdsProof(p,q,x,y,polys)){stats.thirds++;return;}
  const eq=signedFourthAffineConsequences(x,y,polys);
  if(eq.length===0){reported(p,q,x,y);return;}
  const imposed=impose(x,y,eq);
  if(!imposed){stats.fourthOrder++;return;}
  const [a,b]=imposed;
  if(a[0].length>=x[0].length){reported(p,q,x,y);return;}
  const left=tighterType(p,a),right=tighterType(q,b);
  if(!left||!right||align(a,b)||recognized(left,right,a,b)){stats.fourthOrder++;return;}
  const result=refine(left,right,a,b,true,true);
  if(result.proved)stats.fourthOrder++;
  else for(const k of result.remainders)terminalChart(left,right,k,polarTried);
}
function higherOmegaChart(p,q,x,y,order,old) {
  if(align(x,y)) {stats.identity++;return;}
  const sides=[p,q],forms=[x,y];
  for(const [j,a] of sides.entries()) {
    const i=a.x.findIndex((e,i)=>e<=order&&a.free[i]);
    if(i<0) continue;
    const e=a.x[i];
    const fixed=impose(x,y,[forms[j][i].with(0,forms[j][i][0]-BigInt(e))]);
    if(fixed) {
      const types=sides.map((a,k)=>tighterType(a,fixed[k]));
      if(types.every(Boolean)) higherOmegaChart(...types,...fixed,order,old);
    }
    const upper={...a,x:a.x.with(i,e+12)};
    higherOmegaChart(...sides.with(j,upper),x,y,order,old);
    return;
  }
  const stronger=(u,v,quadratics)=>[
    ...(old?.(u,v,quadratics)??[]),...omegaBoundaryDifference(p,q,u,v,order,7)
  ];
  const result=refine(p,q,x,y,true,true,stronger);
  if(result.proved) stats.omegaHigh++;
  else for(const remainder of result.remainders) terminalChart(p,q,remainder);
}
function afterLowerBoundary(p,q,x,y) {
  if(recognized(p,q,x,y)) {stats.known++;return;}
  const sides=[p,q], forms=[x,y];
  for(const [j,a] of sides.entries()) {
    const i=a.x.findIndex((e,i)=>(e===5||e===6)&&a.free[i]);
    if(i<0) continue;
    const e=a.x[i];
    const fixed=impose(x,y,[forms[j][i].with(0,forms[j][i][0]-BigInt(e))]);
    if(fixed) {
      const types=sides.map((a,k)=>tighterType(a,fixed[k]));
      if(types.every(Boolean)) afterLowerBoundary(...types,...fixed);
    }
    const upper={...a,x:a.x.with(i,e+12)};
    afterLowerBoundary(...sides.with(j,upper),x,y);
    return;
  }
  if(p.lead===2&&[p,q].every(t=>t.x.every(e=>e>=6))&&omegaSixBoundary(p)!==omegaSixBoundary(q)){
    stats.stronger++;
    return;
  }
  const seventh=p.lead===2&&[p,q].every(t=>t.x.every((e,i)=>!t.free[i]||e>7));
  const affineSeventh=seventh&&[p,q].every(t=>t.x.every(e=>e>=4));
  if(p.lead===2) {
    const imposed=omegaBoundaryChart(p,q,x,y,affineSeventh?7:6);
    if(!imposed) {stats.omegaBoundary++;return;}
    [x,y]=imposed;
  }
  if(align(x,y)) {stats.identity++;return;}
  const stronger=cubicConsequences(p,q,x,y);
  const derived=seventh&&!affineSeventh?(u,v,quadratics)=>[
    ...(stronger?.(u,v,quadratics)??[]),...omegaBoundaryDifference(p,q,u,v,7,7)
  ]:stronger;
  const g=refine(p,q,x,y,true,true,derived);
  if(g.proved) stats.stronger++;
  else for (const k of g.remainders) {
    const minimum=Math.min(...p.x,...q.x);
    if(p.lead===2&&4<=minimum&&minimum<=6) {
      const w=k.x[0].map((_,i)=>alternating(k.x.map(row=>row[i])));
      const z=k.y[0].map((_,i)=>alternating(k.y.map(row=>row[i])));
      assert(w.every((n,i)=>n===z[i])||w.every((n,i)=>n===-z[i]));
      higherOmegaChart(p,q,k.x,k.y,minimum+5,derived);
    }else terminalChart(p,q,k);
  }
}
function afterPhase(p,q,x,y) {
  if(align(x,y)) {stats.identity++;return;}
  if(lift(p,x,y)) {stats.lifted++;return;}
  const f=refine(p,q,x,y,true);
  if(f.proved) {stats.refined++;return;}
  for(const h of f.remainders) {
    const a=tighterType(p,h.x),b=tighterType(q,h.y);
    if(!a||!b) {stats.stronger++;continue;}
    if(recognized(a,b,h.x,h.y)) {stats.known++;continue;}
    const g=refine(a,b,h.x,h.y,true,true);
    if(g.proved) stats.stronger++;
    else for (const k of g.remainders) afterLowerBoundary(a,b,k.x,k.y);
  }
}
const pureShape=Array(6).fill(6), allFree=Array(6).fill(true);
const pureSeries=(e,order)=>cubicQuadraticJet(e,pureShape,allFree,order);
const pureFourth=e=>pureSeries(e,4);
const purePolynomials=new Map([4,5].map(order=>{
  const coefficients=Array.from({length:6},(_,r)=>{
    const [a,b,c]=[r,r+6,r+12].map(x=>pureSeries([BigInt(x),0n,0n,0n,0n,0n],order));
    return [a,b.map((v,i)=>v-a[i]),c.map((v,i)=>v-2n*b[i]+a[i])];
  });
  return [order,coefficients];
}));
function fastPure(e,order) {
  const data=purePolynomials.get(order);
  const at=n=>{
    const r=residue(n,6n), k=(n-r)/6n;
    const [a,b,c]=data[Number(r)];
    return a.map((v,i)=>v+k*b[i]+k*(k-1n)/2n*c[i]);
  };
  const a=at(e[0]+e[2]+e[4]),b=at(e[1]+e[3]+e[5]),origin=data[0][0];
  return a.map((v,i)=>v+b[i]-origin[i]);
}
function fastCubic(p,e,order) {
  if(p.x.every(n=>n>order)) return fastPure(e,order);
  p.corrections??=new Map();
  if(!p.corrections.has(order)) {
    const base=p.x.map(BigInt);
    const at=e=>{
      const pure=fastPure(e,order), exact=cubicQuadraticJet(e,p.x,p.free,order);
      return exact.map((v,i)=>v-pure[i]);
    };
    const origin=at(base);
    const columns=p.x.map((n,i)=>p.free[i]&&p.x.some((e,j)=>!p.free[j]&&e<=order-2)?
      at(base.with(i,base[i]+6n)).map((v,j)=>v-origin[j]):[0n,0n]);
    p.corrections.set(order,[origin,columns]);
  }
  const [origin,columns]=p.corrections.get(order);
  return fastPure(e,order).map((v,j)=>columns.reduce((a,b,i)=>a+(e[i]-BigInt(p.x[i]))/6n*b[j],v+origin[j]));
}
const alternating=e=>e.reduce((s,v,i)=>s+(i%2?-v:v),0n);
const phaseOf=(x,side)=>residue(x.reduce((s,e,i)=>s+(i%2===side?e:0),0),6);
function correction(p) {
  if(p.correction) return p.correction;
  if(p.x.every(e=>e>=5)) return p.correction=[0n,0n];
  const e=p.x.map(BigInt), zero=pureFourth(e), exact=cubicQuadraticJet(e,p.x,p.free,4);
  return p.correction=exact.map((v,i)=>v-zero[i]);
}
function alternation(p,q,x,y) {
  const w=x[0].map((_,i)=>alternating(x.map(r=>r[i])));
  const z=y[0].map((_,i)=>alternating(y.map(r=>r[i])));
  const difference=w.map((n,i)=>n-z[i]), plus=w.map((n,i)=>n+z[i]);
  if(p.lead===4&&secondTwoPhases(p,q))
    return [impose(x,y,[difference]),impose(x,y,[plus])].filter(Boolean);
  if(p.lead!==2) return [[x,y]];
  const left=correction(p),right=correction(q);
  if(!left.every((a,i)=>a===right[i])) return [];
  const p0=phaseOf(p.x,0),p1=phaseOf(p.x,1);
  if(p0!==p1) {
    const eq=p0===phaseOf(q.x,0)?difference:plus;
    return [impose(x,y,[eq])].filter(Boolean);
  }
  return [impose(x,y,[difference]),impose(x,y,[plus])].filter(Boolean);
}
function sieveChart(p,q,x,y) {
  if(align(x,y)) {stats.identity++;return;}
  if(recognized(p,q,x,y)) {stats.known++;return;}
  if(affinePairUnitLiftingPrime(p.x,x,y)||affinePairUnitLiftingPrime(p.x,x,y.toReversed())){stats.lifted++;return;}
  const f=refine(p,q,x,y);
  if(f.proved){stats.initialClosed++;return;}
  for(const {x,y,dimension} of f.remainders) for(let mask=0;mask<2**dimension;mask++) {
    stats.parity++;
    const bits=Array.from({length:dimension},(_,i)=>BigInt(mask>>i&1));
    const shift = rows=>rows.map(row=>[value(row,bits),...row.slice(1).map(n=>2n*n)]);
    const a=shift(x),b=shift(y);
    if(phaseFingerprint(phaseRep(a,p))!==phaseFingerprint(phaseRep(b,q))) {stats.field13++;continue;}
    const chart=signedChart(a,b,dimension);
    if(!chart) {stats.signed++;continue;}
    afterPhase(p,q,...chart);
  }
}
function j11Chart(p,q,x,y) {
  if(p.lead!==2) return [x,y];
  const at=t=>coefficientsThrough(p.words,x.map(r=>value(r,t)),11)[11]-
    coefficientsThrough(q.words,y.map(r=>value(r,t)),11)[11];
  const zero=x[0].slice(1).map(()=>0n), c=at(zero);
  const equation=[c,...zero.map((_,i)=>at(zero.with(i,1n))-c)];
  return impose(x,y,[equation]);
}
function mainPair(p,q) {
  if(!compatiblePhase(p,q)) {stats.parityPre++;return;}
  const [status,rows,count]=rationalSystem(columns(p),columns(q));
  if(status!=='survived') return;
  const chart=integerLattice(rows,count);
  if(!chart) return;
  stats.int++;
  const [x,offset]=forms(p.x,chart,0),[y]=forms(q.x,chart,offset);
  if(align(x,y)) {stats.identity++;return;}
  const cases=alternation(p,q,x,y);
  if(cases.length===0) stats.alternating++;
  for(const [left,right] of cases) {
    const j11=j11Chart(p,q,left,right);
    if(j11) sieveChart(p,q,...j11);
  }
}
for (const bucket of buckets.values()) for (let i=0;i<bucket.length;i++) for (let j=i;j<bucket.length;j++) {
  if(touched!==null&&!bucket[i].x.includes(touched)&&!bucket[j].x.includes(touched))continue;
  mainPair(bucket[i],bucket[j]);
  stats.compared++;
  if(process.env.SIX_SPINE_PROGRESS&&stats.compared%50000===0) console.log(JSON.stringify(stats));
}
assert.equal(stats.compared,pairs);

const stride=Math.max(1,Math.floor(stats.types/64));
let seen=0;
for(const bucket of buckets.values()) for(const p of bucket) {
  if(seen++%stride!==0||stats.directChecks>=64) continue;
  const shifts=p.x.map((e,i)=>e>=cutoff?(i+stats.directChecks)%3:0);
  const x=p.x.map((e,i)=>e+step*shifts[i]), polynomial=specialization(x.map(e=>e+1));
  const low=coefficientsThrough(p.words,x.map(BigInt),11);
  assert.deepEqual(low,polynomial.slice(0,12));
  const w13=wordsThrough(x,13), e=x.map(BigInt);
  assert.equal(24n*polynomial[13],24n*coefficientsThrough(w13,e,13)[13]+fourthLiftNumerator(w13,e));
  const tail=Math.min(16,Math.min(...x)+6);
  if(tail>=14) assert.equal(positiveTailFingerprint(x,tail),
    polynomial.slice(14,tail+1).map(n=>n%3n).join());
  assert.deepEqual(fieldFingerprint(p.x),fieldPoints.map(([m,q])=>Number(polynomial.reduceRight(
    (s,v)=>(s*BigInt(q)+v)%BigInt(m),0n))));
  const [origin,slopes]=columns(p), variables=shifts.filter((_,i)=>p.free[i]);
  assert.deepEqual(affine(x,p.words).coordinates,origin.map((v,i)=>
    v+slopes.reduce((sum,row,j)=>sum+row[i]*BigInt(variables[j]),0n)));
  for(const order of [4,5]) if(p.x.every((e,i)=>!p.free[i]||e>order)) {
    assert.deepEqual(fastCubic(p,x.map(BigInt),order),cubicQuadraticJet(x.map(BigInt),p.x,p.free,order));
  }
  stats.directChecks++;
}
console.log(JSON.stringify({stats,outcomes,openTypes,openPhases}));
assert.equal(stats.remaining,0);
