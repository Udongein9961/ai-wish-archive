import assert from 'node:assert/strict';
import { pathToFileURL } from 'node:url';
import { periodicFingerprint, roots, signedJet, varianceDifference } from './check-four-long-spine.mjs';
import { refineQuadraticChart } from './quadratic-affine-refinement.mjs';
import { coefficientsThrough, wordsThrough } from './six-spine-coefficient-data.mjs';
import { highPhaseAffineChart, highPhaseFieldScreen } from './check-six-high-phase-field.mjs';

const lower = 7, period = 12;
const points = [[13,2],[13,3],[13,4],[13,5],[13,6],[13,7],[7,2],[7,3],[9,2],
  [16,3],[16,5],[16,7],[25,7],[49,44]];
const fingerprint = periodicFingerprint(points,lower,period);
const stencil = wordsThrough(Array(6).fill(lower),13).filter(({weight})=>weight>=10);
assert(stencil.every(({word})=>word.every(c=>c!==0)));
const mod = (x,m) => (x%m+m)%m;
const weights = [243,-81,27,-9,3,-1];

function isCanonical(x) {
  for(let i=0;i<3;i++) if(x[i]!==x[5-i]) return x[i]<x[5-i];
  return true;
}

function* phases(total,prefix=[],partial=0) {
  if(prefix.length===5) {
    const e=lower+mod(total-partial-lower,period);
    const x=[...prefix,e];
    if(isCanonical(x)) yield x;
    return;
  }
  for(let e=lower;e<lower+period;e++) yield* phases(total,[...prefix,e],partial+e);
}

function phaseKey(x) {
  const [a,b,c,d,e,f]=x, h=b+e, z=c-d, k=2*h+c+d;
  const phases=[(a+c+e)%period,(b+d+f)%period].sort((x,y)=>x-y);
  let variance=0;
  for(let i=0;i<6;i++) for(let j=0;j<6;j++)
    variance+=(x[i]-3)*(x[j]-3)*weights[Math.abs(i-j)];
  return [...phases,k%period,mod(z*z-4*h,24),mod(variance,24),fingerprint(x)].join();
}

export function highPhaseInvariants(x,y) {
  const k=2n*(x[1]+x[4])+x[2]+x[3];
  assert.equal(k,2n*(y[1]+y[4])+y[2]+y[3]);
  const u=coefficientsThrough(stencil,x,13), v=coefficientsThrough(stencil,y,13);
  const d12=u[12]-v[12], d13=u[13]-v[13];
  return [varianceDifference(x,y),d12,2n*d13-k*d12,...roots.flatMap(root=>{
    const a=signedJet(x,root), b=signedJet(y,root);
    return a.slice(4).map((n,i)=>n-b[4+i]);
  })];
}

function main() {
const args=process.argv.slice(2);
const totals=args.length?args.map(Number):Array.from({length:period},(_,i)=>i);
let pending=0;
for(const total of totals) {
  assert(Number.isInteger(total)&&total>=0&&total<period);
  const stats={total,types:0,keys:0,pairs:0,oriented:0,integer:0,quadratic:0,
    finite:0,finiteCases:0,folded:0,open:0};
  const map=new Map();
  for(const x of phases(total)) {
    const key=phaseKey(x);
    const bucket=map.get(key)??[];
    bucket.push(x);
    map.set(key,bucket);
    stats.types++;
  }
  stats.keys=map.size;
  console.log(JSON.stringify({stage:'phases',...stats}));
  for(const bucket of map.values()) for(let i=0;i<bucket.length;i++)
    for(let j=i+1;j<bucket.length;j++) {
      stats.pairs++;
      const left=bucket[i], right=bucket[j];
      for(const opponent of [right,right.toReversed()]) {
        stats.oriented++;
        const chart=highPhaseAffineChart(left,opponent);
        if(!chart) continue;
        stats.integer++;
        const refined=refineQuadraticChart(...chart,{
          lowerLeft:left, lowerRight:opponent, invariantDifference:highPhaseInvariants,
        });
        if(refined.proved) {stats.quadratic++;continue;}
        for(const {x,y} of refined.remainders) {
          const test=highPhaseFieldScreen(x,y);
          stats.finiteCases+=test.trials.reduce((n,t)=>n+(t.skipped?0:t.cases),0);
          stats.folded+=test.trials.reduce((n,t)=>n+(t.folded??0),0);
          if(test.excluded) stats.finite++;
          else {
            stats.open++;
            console.log(JSON.stringify({left,right:opponent,x,y,trials:test.trials},
              (_,v)=>typeof v==='bigint'?v.toString():v));
          }
        }
      }
    }
  console.log(JSON.stringify({stage:'complete',...stats}));
  pending+=stats.open;
}
assert.equal(pending,0);
}
if(process.argv[1]&&pathToFileURL(process.argv[1]).href===import.meta.url) main();
