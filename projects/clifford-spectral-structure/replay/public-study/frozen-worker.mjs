import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {createInterface} from 'node:readline';
import {performance} from 'node:perf_hooks';
import {spectrumPlan, gramConflict, packed, affine} from './frozen-gram.mjs';

const bytes = readFileSync(new URL('./frozen-gram.mjs',import.meta.url));
if (createHash('sha256').update(bytes).digest('hex') !==
    '3f87e80dc0731fdd1813b9f3a528f6e2e9c4d60bbfb4a3dfb818ec97715cff8e')
  throw Error('Frozen algorithm hash mismatch');

for await (const line of createInterface({input:process.stdin})) {
  const {n,labels,a,b,gains,diagnose} = JSON.parse(line);
  const start = performance.now();
  const plan = spectrumPlan(labels,n);
  const spectra = plan ? gains.map(([x,y]) => {
    const c = a.map((v,i) => v*x+b[i]*y);
    const values = plan.evaluate(c).map(Math.sqrt).sort();
    return Array.from({length:2**n},(_,i)=>values[Math.floor(i/plan.multiplicity)]);
  }) : null;
  const ms = performance.now()-start;
  const diag = diagnose ? {affine:affine(labels).rank, gram:packed(labels,n).rank,
    conflict:gramConflict(labels,n), groups:plan?.groups, multiplicity:plan?.multiplicity} : {};
  process.stdout.write(JSON.stringify({spectra,ms,...diag})+'\n');
}
