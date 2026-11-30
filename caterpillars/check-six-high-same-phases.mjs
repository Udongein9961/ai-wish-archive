import assert from 'node:assert/strict';
import { pathToFileURL } from 'node:url';
import { highPhaseFlags } from './six-high-phase-records.mjs';
import { roots, signedJet } from './check-four-long-spine.mjs';
import { unitLiftRows } from './leaf-exponent-lifting.mjs';
import { hasFullColumnRank } from './check-six-high-phase-field.mjs';

const first=7, period=12, primes=[13,7,5,37,19,61,17,29,73,97,109];
const mod=(x,m)=>(x%m+m)%m;
const affineCache=new Map();

function* phases(total,prefix=[],partial=0) {
  if(prefix.length===5) {
    const e=first+mod(total-partial-first,period), x=[...prefix,e];
    for(let i=0;i<3;i++) if(x[i]!==x[5-i]) {
      if(x[i]<x[5-i]) yield x;
      return;
    }
    yield x;
    return;
  }
  for(let e=first;e<first+period;e++) yield* phases(total,[...prefix,e],partial+e);
}

export function signedLinearForms(phase) {
  const key=phase.map(e=>e%4).join();
  if(affineCache.has(key)) return affineCache.get(key);
  const base=phase.map(e=>BigInt(e%4));
  const derivative=x=>roots.flatMap(root=>signedJet(x,root).slice(2,4));
  const origin=derivative(base), forms=[Array(6).fill(1),[0,2,1,1,2,0]];
  const columns=base.map((e,i)=>derivative(base.with(i,e+4n)));
  for(const [j,v] of origin.entries()){
    const values=columns.map(col=>{
      assert.equal((col[j]-v)%4n,0n);
      return Number((col[j]-v)/4n);
    });
    if(values.some(n=>n!==0)) forms.push(values);
  }
  affineCache.set(key,forms);
  return forms;
}

function recognized(phase) {
  if(phase.every(e=>e%2===1)) return 'odd';
  if(phase.every(e=>e%2===0&&e>=10)&&phase.reduce((s,e)=>s+e,0)%4===0&&
      (phase[2]-phase[3])%4===0) return 'even';
  return null;
}

function main() {
const totals=process.argv.length>2?process.argv.slice(2).map(Number):Array.from({length:12},(_,i)=>i);
for(const total of totals) {
  assert(Number.isInteger(total)&&0<=total&&total<12);
  const stats={total,types:0,odd:0,even:0,prime:{},open:0,palindromic:0,swapped:0};
  for(const phase of phases(total)) {
    stats.types++;
    const known=recognized(phase);
    if(known) {stats[known]++;continue;}
    const {palindromic,swapped}=highPhaseFlags(phase);
    const forms=[...signedLinearForms(phase)];
    if(!swapped) forms.push([1,0,1,0,1,0]);
    const p=primes.find(prime=>hasFullColumnRank(
      [...forms,...unitLiftRows(phase,period,prime)].map(row=>row.map(n=>mod(n,prime))),6,prime));
    if(p) {stats.prime[p]=(stats.prime[p]??0)+1;continue;}
    stats.open++;
    if(palindromic) stats.palindromic++;
    if(swapped) stats.swapped++;
    if(process.env.SIX_SPINE_RESIDUALS) console.log(JSON.stringify({phase,palindromic,swapped}));
  }
  console.log(JSON.stringify(stats));
}
}
if(process.argv[1]&&pathToFileURL(process.argv[1]).href===import.meta.url) main();
