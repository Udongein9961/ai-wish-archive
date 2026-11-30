import assert from 'node:assert/strict';
import { readHighPhaseFiles } from './six-high-phase-records.mjs';
import { highPhaseDirectionModes } from './check-six-high-same-polar.mjs';
import { highPhaseAffineChart, highPhaseFieldScreen } from './check-six-high-phase-field.mjs';
import { highPhaseInvariants } from './check-six-high-cross-phases.mjs';
import { refineQuadraticChart } from './quadratic-affine-refinement.mjs';
import { ghostReflectionCertificate, palindromeCertificate } from './check-six-high-palindromic.mjs';

const center=rows=>rows[2].map((v,i)=>v-rows[3][i]);
const primes=process.env.SIX_SPINE_PRIMES?.split(',').map(Number);
const requireClosed=Boolean(process.env.SIX_SPINE_REQUIRE_CLOSED);
const expectedTotal=process.env.SIX_SPINE_EXPECTED_TYPES;
const paths=process.argv.slice(2);
if(requireClosed) assert(paths.length>0,'strict closure requires at least one input file');
if(requireClosed&&expectedTotal!==undefined) {
  assert(/^\d+$/.test(expectedTotal)&&Number.isSafeInteger(Number(expectedTotal)),
    'SIX_SPINE_EXPECTED_TYPES must be a nonnegative safe integer');
}
function secondOrder(phase,period,prime) {
  const opts={period,primes:[prime]};
  return Boolean((phase.every((e,i)=>e===phase[5-i])&&palindromeCertificate(phase,opts))||
    ghostReflectionCertificate(phase,opts));
}
function centerRecognized(phase,x,y) {
  const p=center(x), q=center(y);
  if([p,q].every(form=>-1n<=form[0]&&form[0]<=1n&&form.slice(1).every(v=>v===0n))) return true;
  const canUse=phase.every(e=>e>=9)||phase.every(e=>e%2===0);
  return canUse&&(p.every((v,i)=>v===q[i])||p.every((v,i)=>v===-q[i]));
}

const inputs=readHighPhaseFiles(paths,'hensel',highPhaseDirectionModes);
if(requireClosed) {
  for(const {path,summaries} of inputs) {
    assert(summaries.length>0||expectedTotal!==undefined,
      `${path}: missing upstream count (provide the Hensel summary or SIX_SPINE_EXPECTED_TYPES)`);
  }
  if(expectedTotal!==undefined) {
    const typesRead=inputs.reduce((sum,{candidates})=>sum+candidates.length,0);
    assert.equal(typesRead,Number(expectedTotal),`expected ${expectedTotal} types in total, read ${typesRead}`);
  }
}
for(const {path,candidates} of inputs){
  const stats={path,types:0,closed:0,remaining:0,modes:0,affine:0,center:0,palindrome:0,ghost:0,
    quadratic:0,finite:0,finiteCases:0,folded:0,identical:0,second:0,open:0};
  for(const {phase,modes,palindromic} of candidates){
    stats.types++;
    if(palindromic&&palindromeCertificate(phase)){
      stats.palindrome++;
      stats.closed++;
      continue;
    }
    if(ghostReflectionCertificate(phase)){
      stats.ghost++;
      stats.closed++;
      continue;
    }
    let pending=false;
    for(const [i,mode] of modes.entries()) {
      if(mode!=='open'&&mode!=='palindromic') continue;
      stats.modes++;
      const opponent=i===0?phase:phase.toReversed();
      const chart=highPhaseAffineChart(phase,opponent);
      if(!chart){stats.affine++;continue;}
      if(centerRecognized(phase,...chart)){stats.center++;continue;}
      const refined=refineQuadraticChart(...chart,{
        lowerLeft:phase,lowerRight:opponent,invariantDifference:highPhaseInvariants,
      });
      if(refined.proved){stats.quadratic++;continue;}
      for(const {x,y} of refined.remainders) {
        if(centerRecognized(phase,x,y)){stats.center++;continue;}
        const test=highPhaseFieldScreen(x,y,{allowIdentity:true,extraIdentity:secondOrder,...(primes?{primes}:{})});
        stats.finiteCases+=test.trials.reduce((n,t)=>n+(t.skipped?0:t.cases),0);
        stats.folded+=test.trials.reduce((n,t)=>n+(t.folded??0),0);
        stats.identical+=test.trials.reduce((n,t)=>n+(t.identical??0),0);
        stats.second+=test.trials.reduce((n,t)=>n+(t.second??0),0);
        if(test.excluded){stats.finite++;continue;}
        stats.open++;
        pending=true;
        if(process.env.SIX_SPINE_RESIDUALS) console.log(JSON.stringify({left:phase,right:opponent,x,y,
          trials:test.trials,mode:i===0?'direct':'reverse'},(_,v)=>typeof v==='bigint'?v.toString():v));
      }
    }
    if(pending) stats.remaining++; else stats.closed++;
  }
  console.log(JSON.stringify(stats));
  if(requireClosed) assert.equal(stats.remaining,0,`${path}: unresolved types remain`);
}
