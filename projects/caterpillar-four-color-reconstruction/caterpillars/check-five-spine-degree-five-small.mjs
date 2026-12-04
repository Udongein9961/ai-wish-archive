import assert from 'node:assert/strict';
import {specialization} from './coloring-polynomial.mjs';
import {fieldValues,normalizedJet,roots,signedJet,varianceDistance,varianceDifference,rationalSystem,
  integerLattice,quadraticCoefficients,evaluate,permitsResidue,moduli} from './check-four-long-spine.mjs';
import {gcd} from './verify-seven-mark-energy.mjs';
import {affinePairUnitLiftingPrime} from './leaf-exponent-lifting.mjs';
import {polarMeanRow} from './leaf-exponent-chart-lifting.mjs';
import {refineQuadraticChart} from './quadratic-affine-refinement.mjs';
import {checkNormalizedOmegaJet,normalizedOmegaFourth} from './five-spine-degree-five-small-jets.mjs';

const cutoff=5, period=12, max=cutoff+period-1, lo=7, sites=w=>w.flatMap((x,i)=>x>=cutoff?[i]:[]);
const zeros=n=>Array(n).fill(0n);
const colors=[0,1,2,3];
const cached=new Map();
// The fast low-degree recurrence sees only bounded representatives and single-period shifts.
// At most 97 vertices occur, so each coefficient through degree seven is bounded by C(103,7).
function local(e) {
  if(!cached.has(e))cached.set(e,colors.map(c=>{
    let p=Array(lo+1).fill(0);
    p[c]=1;
    for(let i=0;i<e;i++){
      const pp=Array(lo+1).fill(0);
      for(let d=0;d<=lo;d++)if(p[d]!==0)for(const t of colors){
        if(t!==c&&d+t<=lo)pp[d+t]+=p[d];
      }
      p=pp;
    }
    return p;
  }));
  return cached.get(e);
}
function truncated(w) {
  let out=local(w[0]);
  for(const e of w.slice(1)){
    const sums=out[0].map((_,i)=>out[0][i]+out[1][i]+out[2][i]+out[3][i]);
    out=local(e).map((p,c)=>{
      const next=Array(lo+1).fill(0);
      for(let i=0;i<=lo;i++)if(p[i]!==0)for(let j=0;i+j<=lo;j++)next[i+j]+=p[i]*(sums[j]-out[c][j]);
      return next;
    });
  }
  const total=out[0].map((_,i)=>out[0][i]+out[1][i]+out[2][i]+out[3][i]);
  assert(total.every(Number.isSafeInteger));
  return total;
}
function multiplyLow(a,b){
  const out=zeros(lo+1);
  for(let i=0;i<=lo;i++)if(a[i]!==0n)for(let j=0;i+j<=lo;j++)out[i+j]+=a[i]*b[j];
  return out;
}
const unitPowers=colors.map(c=>{
  const factors=[...zeros(lo+1)];
  for(const t of colors)if(t!==0&&t!==c)factors[t]=1n;
  const out=[[1n,...zeros(lo)]];
  for(let k=1;k<=lo;k++)out.push(multiplyLow(out.at(-1),factors));
  return out;
});
const fixedLow=Array.from({length:cutoff},(_,e)=>local(e).map(row=>row.map(BigInt)));
// For legal quotient values, a variable site using color zero has weight at least eight.
// The remaining leaf factors have constant term one and extend by generalized binomials.
function polynomialLow(type,w){
  let state;
  for(const [i,e] of w.entries()){
    const previous=state;
    state=colors.map(c=>{
      let node;
      if(type[i]<cutoff)node=fixedLow[type[i]][c];
      else {
        node=zeros(lo+1);
        if(c!==0){
          let binomial=1n;
          for(let k=0;k<=lo-c;k++){
            for(let t=0;t+c<=lo;t++)node[t+c]+=binomial*unitPowers[c][k][t];
            binomial=binomial*(e-BigInt(k))/BigInt(k+1);
          }
        }
      }
      if(!previous)return node;
      const sum=Array.from({length:lo+1},(_,j)=>previous.reduce((s,row,i)=>i===c?s:s+row[j],0n));
      return multiplyLow(node,sum);
    });
  }
  return state.reduce((s,row)=>s+row[lo],0n);
}
function fieldThirteen(w) {
  return [2,4,6].map(q=>{
    const powers=colors.map(c=>q**c%13);
    const total=powers.reduce((a,b)=>a+b,0);
    let vals=[1,1,1,1];
    for(const e of w){
      const sum=vals.reduce((a,b)=>a+b,0);
      const fs=powers.map(z=>{
        const v=(total-z)%13;
        return z*(e===0?1:(v===0?0:v**(e%12)%13))%13;
      });
      vals=fs.map((f,c)=>f*(sum-vals[c])%13);
    }
    return vals.reduce((a,b)=>a+b,0)*9%13;
  });
}
function data(w, low=truncated(w)){
  const order=w.reduce((s,e)=>s+e,5);
  const cubic=normalizedJet(w).flat();
  const signed=roots.map(root=>signedJet(w.map(BigInt),root));
  const affine=[BigInt(order),BigInt(low[6]),...cubic.slice(4),...signed.flatMap(j=>j.slice(2,4))];
  const key=[order%period,low[5],low[7]%6,...cubic.slice(0,4),...signed.flatMap(j=>j.slice(0,2)),
    ...affine.map(c=>(c%12n+12n)%12n),...fieldValues(w),...fieldThirteen(w),varianceDistance(w.map(BigInt),5)%12n].join();
  return {key,affine};
}
function canonical(w){
  const r=w.toReversed();
  for(let i=0;i<5;i++)if(w[i]!==r[i])return w[i]<r[i]?w:r;
  return w;
}
function forms(w,basis,off){
  const out=w.map(e=>{
    const f=e>=cutoff ? basis[off++].map(p=>BigInt(period)*p) : zeros(basis[0]?.length??1);
    f[0]+=BigInt(e);
    return f;
  });
  return [out,off];
}
const eq=(x,y)=>x.every((z,i)=>z.every((v,j)=>v===y[i][j]));
function second(w){return roots.flatMap(root=>signedJet(w,root).slice(4));}
function fullQuadratics(w,x){
  return [varianceDistance(x,5),polynomialLow(w,x),...second(x),...normalizedOmegaFourth(w,x)];
}
function chartQuadratics(X,Y,dim){
  return quadraticCoefficients(u=>{
    const x=X.map(v=>evaluate(v,u)),y=Y.map(v=>evaluate(v,u)), d=second(y);
    return [varianceDifference(x,y),...second(x).map((v,i)=>v-d[i])];
  },dim);
}
function commonDirection(X,Y) {
  const columns=Array.from({length:X[0].length},(_,j)=>X.map((f,i)=>Y[i][j]-f[j]));
  const nonzero=columns.find(c=>c.some(x=>x!==0n));
  if(!nonzero)return undefined;
  const divisor=nonzero.reduce(gcd,0n);
  const d=nonzero.map(x=>x/divisor);
  const pivot=d.findIndex(x=>x!==0n);
  if(columns.every(c=>d.every((x,i)=>c[i]*d[pivot]===x*c[pivot])))return d;
}
const signQuadratics=new Map();
function pairDirectionalRows(w,v,d) {
  const weights=d.map((_,i)=>d.reduce((s,x,j)=>s+x*(-1n)**BigInt(Math.abs(i-j))*3n**BigInt(4-Math.abs(i-j)),0n));
  const out=[[-6n*weights.reduce((a,b)=>a+b,0n),...weights]];
  if(w.some((e,i)=>(e-v[i])%4!==0))return out;
  const residue=w.map(e=>BigInt(e%4));
  const key=residue.join();
  if(!signQuadratics.has(key))signQuadratics.set(key,quadraticCoefficients(params=>
    second(residue.map((e,i)=>e+4n*params[i])),5));
  for(const q of signQuadratics.get(key)){
    const row=polarMeanRow(q,d);
    const nth=residue.reduce((s,x,i)=>s+x*row[i+1],0n);
    out.push([4n*row[0]-2n*nth,...row.slice(1)]);
  }
  return out;
}
function pairDirectionalResult(w,v,A,B,X,Y) {
  const base=[];
  for(const reverse of [false,true]){
    const right=reverse?Y.toReversed():Y;
    const d=commonDirection(X,right);
    if(!d)continue;
    const vv=reverse?v.toReversed():v;
    for(const row of pairDirectionalRows(w,vv,d))base.push([row,reverse]);
  }
  if(base.length===0)return 'noDirection';
  const dot=(board,row,reverse)=>board.reduce((s,x,i)=>s+BigInt(x)*row[1+(reverse?4-i:i)],0n);
  const left=[[
    ...A[0],...base.map(([r])=>r[0]+dot(w,r,false))
  ],A[1].map((c,j)=>[
    ...c,...base.map(([r])=>BigInt(period)*r[1+sites(w)[j]])
  ])];
  const right=[[
    ...B[0],...base.map(([r,reverse])=>-dot(v,r,reverse))
  ],B[1].map((c,j)=>[
    ...c,...base.map(([r,reverse])=>-BigInt(period)*r[1+(reverse?4-sites(v)[j]:sites(v)[j])])
  ])];
  const [status,rows,count]=rationalSystem(left,right);
  if(status!=='survived')return 'direction'+status;
  if(!integerLattice(rows,count))return 'directionlattice';
  return 'directionLive';
}
function within(w,X,Y,dim){
  const s=sites(w);
  if(dim!==s.length+1)return 'rank'+String(dim-s.length);
  const cols=Array.from({length:dim},(_,j)=>s.map(i=>(Y[i][j+1]-X[i][j+1])/BigInt(period)));
  const v=cols.find(c=>c.some(x=>x!==0n));
  assert(v);
  const g=v.reduce(gcd,0n);
  const d=v.map(x=>x/g);
  const pivot=d.findIndex(x=>x!==0n);
  assert(s.every(i=>X[i][0]===Y[i][0]));
  assert(cols.every(col=>d.every((x,i)=>col[i]*d[pivot]===x*col[pivot])));
  const q=quadraticCoefficients(p=>{
    const a=w.map(BigInt);
    s.forEach((i,j)=>a[i]+=BigInt(period)*p[j]);
    return fullQuadratics(w,a);
  },s.length);
  const rows=q.map(poly=>polarMeanRow(poly,d));
  const cols2=Array.from({length:s.length+1},(_,i)=>rows.map(row=>row[i]));
  const [result,r,k]=rationalSystem([cols2[0],cols2.slice(1)],[zeros(q.length),[]]);
  if(result!=='survived')return result;
  if(!integerLattice(r,k))return 'lattice';
  return 'rank1same';
}
function refinement(w,v,X,Y){
  return refineQuadraticChart(X,Y,{
    lowerLeft:w,lowerRight:v,
    invariantDifference:(x,y)=>{
      const aa=fullQuadratics(w,x),bb=fullQuadratics(v,y);
      return aa.map((c,i)=>c-bb[i]);
    }
  });
}
function lastObstruction(left,right){
  // All three boundary arguments use the fixed-d eighth-coefficient identity in the proof.
  const orient=w=>w[1]===0?w:w.toReversed();
  const first=orient(left), second=orient(right);
  if([first,second].some(w=>w[1]!==0||w[3]<5||[0,2,4].some(i=>w[i]<4)))return;
  if([first,second].every(w=>[0,2,4].every(i=>w[i]>=5)))return 'heavy';
  const aPhase=w=>(w[0]+w[3])%6;
  const rightPhase=w=>(w[2]+w[4])%6;
  const farDiff=(first[4]===4)!==(second[4]===4);
  if(farDiff&&first[0]%6===second[0]%6)return 'farEndpoint';
  if(!farDiff&&aPhase(first)!==rightPhase(first)
    && (first[0]%6!==second[0]%6||(first[0]===4)!==(second[0]===4)))return 'distinctPhases';
  if(aPhase(first)===rightPhase(first)&&aPhase(second)===rightPhase(second)){
    const exceptional=w=>{
      const values=w.map(BigInt);
      const q=normalizedOmegaFourth(w,values);
      const r=normalizedOmegaFourth(w.map(e=>e===4?16:e),values);
      return q.map((x,i)=>x-r[i]);
    };
    const e=exceptional(first), f=exceptional(second);
    if(e.some((x,i)=>(x-f[i])%24n!==0n))return 'omegaFourth';
  }
}
const bins=new Map(), seen=new Set();
const status={types:0,keys:0,compared:0,rational:0,integer:0,identity:0,modular:0,unitLift:0,
  within:{},coverage:{},direction:{},refined:{},last:{}};
function add(w0){
  const w=canonical(w0), id=w.join();
  if(seen.has(id))return;
  seen.add(id);
  const low=truncated(w);
  if(low[5]===0||low[5]>3||low.slice(0,5).some(x=>x!==0))return;
  const {key,affine}=data(w,low);
  const slopes=sites(w).map(i=>{
    const z=w.slice();z[i]+=period;
    const d=data(z).affine;
    return d.map((v,j)=>v-affine[j]);
  });
  const bucket=bins.get(key)??[];
  bucket.push([w,[affine,slopes]]);
  bins.set(key,bucket);
  status.types++;
  status.coverage[low[5]]=(status.coverage[low[5]]??0)+1;
}
for(let a=1;a<=max;a++)for(let c=0;c<=max;c++)for(let d=2;d<=max;d++)for(let e=1;e<=max;e++)add([a,0,c,d,e]);
for(let b=1;b<=max;b++)for(let d=1;d<=max;d++)for(let e=2;e<=max;e++)add([1,b,0,d,e]);
for(let a=1;a<=max;a++)for(let c=0;c<=max;c++)for(let e=a;e<=max;e++)add([a,1,c,1,e]);
for(let b=1;b<=max;b++)for(let d=b;d<=max;d++)add([1,b,1,d,1]);
status.keys=bins.size;
const terminal=[];
for(const bucket of bins.values())for(let i=0;i<bucket.length;i++)for(let j=i;j<bucket.length;j++){
  status.compared++;
  const [w,A]=bucket[i], [v,B]=bucket[j];
  const [result,rows,count]=rationalSystem(A,B);
  if(result!=='survived')continue;
  status.rational++;
  const chart=integerLattice(rows,count);
  if(!chart)continue;
  status.integer++;
  const {basis,dimension}=chart;
  const [X,k]=forms(w,basis,0),[Y]=forms(v,basis,k);
  if(eq(X,Y)||eq(X,Y.toReversed())){status.identity++;continue;}
  const group=i===j?'within':'cross';
  if(group==='cross'){
    if (affinePairUnitLiftingPrime(w,X,Y) || affinePairUnitLiftingPrime(w,X,Y.toReversed())){
      status.unitLift++;continue;
    }
    const direction=pairDirectionalResult(w,v,A,B,X,Y);
    status.direction[direction]=(status.direction[direction]??0)+1;
    if(direction!=='directionLive'&&direction!=='noDirection')continue;
    const p=chartQuadratics(X,Y,dimension);
    if(moduli.some(m=>!permitsResidue(p,m,dimension))){status.modular++;continue;}
    const out=refinement(w,v,X,Y);
    for(const [k,v] of Object.entries(out.outcomes))status.refined[k]=(status.refined[k]??0)+v;
    if(out.proved)continue;
    const last=lastObstruction(w,v);
    assert(last,`Unresolved comparison ${w} versus ${v}`);
    status.last[last]=(status.last[last]??0)+out.remainders.length;
    terminal.push([last,w,v]);
  } else {
    const label=within(w,X,Y,dimension);
    if(label.startsWith('rank') && (affinePairUnitLiftingPrime(w,X,Y) || affinePairUnitLiftingPrime(w,X,Y.toReversed()))){
      status.unitLift++;continue;
    }
    if(label.startsWith('rank')){
      const direction=pairDirectionalResult(w,v,A,B,X,Y);
      status.direction[direction]=(status.direction[direction]??0)+1;
      if(direction!=='directionLive'&&direction!=='noDirection')continue;
      const out=refinement(w,v,X,Y);
      for(const [k,v] of Object.entries(out.outcomes))status.refined[k]=(status.refined[k]??0)+v;
      assert(out.proved,`Unresolved comparison within ${w}`);
      continue;
    }
    status.within[label]=(status.within[label]??0)+1;
  }
}
const fullPolynomial=w=>specialization(w.map(e=>e+1));
let directChecks=0, eighthChecks=0, ninthChecks=0;
for(const [,left,right] of terminal)for(const w of [left,right]){
  const examples=[w,...sites(w).map(i=>w.with(i,w[i]+period))];
  const representativeKey=data(w).key;
  for(const leaves of examples){
    const row=fullPolynomial(leaves);
    assert.deepEqual(truncated(leaves).map(BigInt),row.slice(0,lo+1));
    assert.equal(polynomialLow(w,leaves.map(BigInt)),row[lo]);
    assert.equal(data(leaves).key,representativeKey);
    assert.deepEqual(fieldThirteen(leaves),[2n,4n,6n].map(q=>Number(
      row.reduceRight((p,c)=>(q*p+c)%13n,0n))));
    checkNormalizedOmegaJet(leaves,row);
    directChecks++;
  }
}
for(let A=12;A<=24;A++)for(const d of [5,7,12]){
  let eighth;
  for(let a=4;a<=A-8;a++){
    let ninth;
    for(let c=4;c<=A-a-4;c++){
      const e=A-a-c, row=fullPolynomial([a,0,c,d,e]);
      assert.equal(row[6],BigInt(d+3));
      const u=row[8]-BigInt(a*a-(A-d+2)*a+2*Number(e===4));
      eighth??=u;
      assert.equal(u,eighth);
      eighthChecks++;
      if(Math.min(a,c,e)>=5){
        const v=row[9]-BigInt(c*c+e*e+2*Number(e===5));
        ninth??=v;
        assert.equal(v,ninth);
        ninthChecks++;
      }
    }
  }
}
assert.deepEqual(terminal,[
  ['distinctPhases',[4,0,16,11,12],[5,0,15,11,12]],
  ['heavy',[5,0,15,11,12],[12,11,16,0,16]],
  ['omegaFourth',[4,0,6,12,16],[16,0,6,12,16]],
  ['farEndpoint',[4,12,6,0,16],[16,0,6,12,16]],
  ['heavy',[9,0,15,11,12],[12,11,8,0,16]],
  ['heavy',[12,11,15,0,13],[12,11,12,0,16]],
  ['heavy',[7,0,9,11,12],[10,0,6,11,12]]
]);
console.log(JSON.stringify({...status,directChecks,eighthChecks,ninthChecks,terminal}));
