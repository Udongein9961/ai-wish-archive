import assert from 'node:assert/strict';
import {readFileSync, writeFileSync} from 'node:fs';
import {cpus} from 'node:os';
import {performance} from 'node:perf_hooks';
import {allMasks, possible, maximize, sites, hist, snapSignal, energies, flipped,
  selectWindowProbe} from './window-probes.mjs';

// Sum the unmeasured spins analytically. Only the field at one tip of the
// target changes. cos(a+b)-cos(a-b)=-2 sin(a) sin(b).
function productSignal(n, edges, mask, pct) {
  const selected = sites(mask,n), active = [];
  let squares = 0;
  for (let [u,v,w] of edges) {
    if (Boolean(mask & (1<<u)) === Boolean(mask & (1<<v))) continue;
    if (!(mask & (1<<u))) [u,v] = [v,u];
    active.push([selected.indexOf(u),v,w]);
    squares += w*w;
  }
  const [inside,tip,w] = active[0]; // graph screen ensures target crosses
  const count = 2**(selected.length-1), terms = new Map();
  for (let bits=0;bits<count;bits++) {
    const f = Array(n).fill(0);
    for (const [i,j,c] of active) f[j] += bits & (1<<i) ? -c : c;
    const target = bits & (1<<inside) ? -w : w, rest = f[tip]-target;
    if (!rest) continue;
    f[tip] = 0;
    const cos = f.filter(Boolean).map(Math.abs).sort((a,b)=>a-b);
    const sin = Math.abs(rest), key = [sin,...cos].join(',');
    const term = terms.get(key) ?? {sin,cos,weight:0};
    term.weight -= 2*Math.sign(rest*target);
    terms.set(key,term);
  }
  const rows = [...terms.values()].filter(term=>term.weight);
  const visibility = (1-2*pct/100)**(2*selected.length);
  // Each model's autocorrelation is a positive cosine mixture with
  // second spectral moment 4 sum_cut J^2. The two bounds add.
  const curvature = rows.length ? 8*visibility*squares : 0;
  return {curvature,value(t) {
    let total = 0;
    for (const {sin,cos,weight} of rows) {
      let product = weight*Math.sin(2*t*sin);
      for (const field of cos) product *= Math.cos(2*t*field);
      total += product;
    }
    return Math.abs(total*Math.sin(2*t*Math.abs(w))*visibility/count);
  }};
}

export function selectProductProbe({n,k,edges,pct,T}) {
  const masks = allMasks(n,k);
  let best = {best:0, time:0, mask:masks[0]};
  for (const mask of masks) {
    if (!possible(n,edges,mask)) continue;
    const peak = maximize(productSignal(n,edges,mask,pct),T,best.best);
    if (peak.best>best.best) best = {...peak,mask};
  }
  return best;
}

if (import.meta.main) {
  const source = JSON.parse(readFileSync(new URL('window-results.json',import.meta.url)));
  const rows = [];
  for (const row of source.rows) {
    const {n,k,edges,pct,b,q,seed} = row.spec;
    const mass = edges.reduce((sum,e)=>sum+Math.abs(e[2]),0);
    const e = energies(n,edges), f = energies(n,flipped(edges));
    let checks = 0, maxError = 0;
    for (const mask of allMasks(n,k)) {
      if (!possible(n,edges,mask)) continue;
      const product = productSignal(n,edges,mask,pct), d = hist(e,f,mask,mass);
      const scale = (1-2*pct/100)**(2*sites(mask,n).length)/e.length;
      for (let i=0;i<9;i++) {
        const t = row.T*i/8;
        const reference = Math.abs(d.reduce((s,v,j)=>s+v*Math.cos(2*j*t),0)*scale);
        maxError = Math.max(maxError, Math.abs(reference-product.value(t)));
        checks++;
      }
    }
    assert.ok(maxError<1e-12);
    const samples = {cut:[],product:[]}, designs = {};
    for (let rep=-2;rep<9;rep++) {
      for (const method of rep%2===0 ? ['cut','product'] : ['product','cut']) {
        const start = performance.now();
        const result = method==='product' ? selectProductProbe({...row.spec,T:row.T}) : selectWindowProbe({...row.spec,T:row.T});
        const elapsed = performance.now()-start;
        if (rep>=0) samples[method].push(elapsed);
        designs[method] = result;
      }
    }
    const verified = {};
    for (const [method,v] of Object.entries(designs)) {
      const x = Math.max(Math.ceil(2**20*b/q),Math.round(Math.cos(2*v.time)*2**20));
      const lower = snapSignal(hist(e,f,v.mask,mass),n,sites(v.mask,n).length,pct,x);
      const regretUpper = row.exactOpt[1]-lower;
      assert.ok(regretUpper<source.EPS+0.00003);
      verified[method] = {mask:v.mask,xNumerator:x,gapLower:lower,regretUpper};
    }
    const medians = Object.fromEntries(Object.entries(samples).map(([key,s])=>[key,s.toSorted((a,b)=>a-b)[4]]));
    rows.push({seed,n,k,pct,b,q,checks,maxError,verified,medians,samples});
  }
  writeFileSync(new URL('ising-product-results.json',import.meta.url),JSON.stringify({cpu:cpus()[0].model,node:process.version,rows},null,2));
  console.log(rows.map(r=>[r.seed,r.b,r.q,r.pct,r.medians,r.verified.product.regretUpper]));
}
