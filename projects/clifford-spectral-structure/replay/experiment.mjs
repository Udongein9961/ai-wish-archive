import assert from 'node:assert/strict';
import {cpus, platform, release, arch} from 'node:os';
import {performance} from 'node:perf_hooks';
import {writeFileSync} from 'node:fs';
import {fileURLToPath} from 'node:url';
import {adaptive, affine, Basis, bitGraph, certifies, cliqueScan, fastPairs, packed, packedCore, pairScan,
  parity, q, skeleton, spectrumPlan, walsh, xorTransform} from './gram.mjs';

function prng(seed) {
  let state = seed;
  return () => {
    state ^= state << 13;
    state ^= state >>> 17;
    state ^= state << 5;
    return state >>> 0;
  };
}
function shuffle(arr, next) {
  for (let i = arr.length-1; i > 0; i--) {
    const j = next() % (i+1);
    [arr[i], arr[j]] = [arr[j], arr[i]];
  }
  return arr;
}
function sameSpace(a, b) {
  assert.equal(a.rank, b.rank);
  for (const u of a.rows()) assert.equal(b.reduce(u), 0);
}
function span(labels) {
  const s = new Basis();
  for (const u of labels) s.add(u);
  return s;
}
function exactGram(labels, coeffs, n) {
  // Ordered products include transpose sign and all coefficient collisions.
  const result = new Map();
  for (let i = 0; i < labels.length; i++) {
    for (let j = 0; j < labels.length; j++) {
      const u = labels[i], v = labels[j];
      const bit = parity((u >>> n) & (u ^ v));
      const diff = u ^ v;
      result.set(diff, (result.get(diff) || 0) + (bit ? -1 : 1)*coeffs[i]*coeffs[j]);
    }
  }
  return new Map([...result].filter(([,val]) => val !== 0));
}
function dense(labels, coeffs, n) {
  const size = 1 << n;
  const a = Array.from({length:size}, () => new Float64Array(size));
  for (let i = 0; i < labels.length; i++) {
    const u = labels[i];
    for (let b = 0; b < size; b++) {
      const row = b ^ (u & (size-1));
      a[row][b] += parity((u >>> n) & b) ? -coeffs[i] : coeffs[i];
    }
  }
  return a;
}
function checkDense(labels, coeffs, n) {
  const a = dense(labels,coeffs,n);
  const gram = exactGram(labels,coeffs,n);
  const b = dense([...gram.keys()], [...gram.values()], n);
  for (let i = 0; i < a.length; i++) {
    for (let j = 0; j < a.length; j++) {
      let sum = 0;
      for (let k = 0; k < a.length; k++) sum += a[k][i]*a[k][j];
      assert.equal(sum, b[i][j]);
    }
  }
  return gram;
}
function independentOracle(labels, n) {
  // The matrices are multiplied as arrays. Polarization at e_i+e_j
  // isolates each degree-two coefficient. Label identification uses column 0
  // for the translation and the signs on the n unit input columns for z.
  const ops = labels.map(u => dense([u], [1], n));
  const size = 1 << n;
  const space = new Basis();
  for (let i = 0; i < labels.length; i++) {
    for (let j = 0; j < i; j++) {
      const a = ops[i], b = ops[j];
      function entry(r,c) {
        let val = 0;
        for (let k = 0; k < size; k++) val += a[k][r]*b[k][c] + b[k][r]*a[k][c];
        return val;
      }
      for (let x = 0; x < size; x++) {
        const sign = entry(x,0);
        if (!sign) continue;
        let z = 0;
        for (let k = 0; k < n; k++) {
          const c = 1 << k;
          if (entry(x ^ c,c) !== sign) z |= c;
        }
        space.add(x | (z << n));
      }
    }
  }
  return space;
}
function dirac(d) {
  const n = 2*d, labels = [], coeffs = [];
  for (let i = 0; i < d; i++) {
    const gamma = (1 << i) | (((1 << i)-1) << n);
    labels.push(gamma, gamma | (1 << (d+i)));
    coeffs.push(1,-1);
  }
  return {n, labels, coeffs};
}
function validate(methods) {
  const histogram = {};
  // Cache all 120 matrix-derived edge labels, then enumerate all supports.
  const edges = Array.from({length:16}, (_,i) =>
    Array.from({length:i}, (_,j) => independentOracle([i,j],2).rows()[0] || 0));
  for (let mask = 0; mask < 65536; mask++) {
    const labels = Array.from({length:16}, (_,i) => i).filter(i => mask & (1 << i));
    const oracle = new Basis();
    for (const u of labels) for (const v of labels) if (v < u) oracle.add(edges[u][v]);
    for (const fn of Object.values(methods)) sameSpace(oracle,fn(labels,2));
    if (methods.packed) sameSpace(oracle,packedCore(labels,2));
    assert.equal(certifies(labels,2,oracle),true);
    if (oracle.rank) assert.equal(certifies(labels,2,span(oracle.rows().slice(1))),false);
    const gap = affine(labels).rank-oracle.rank;
    histogram[gap] = (histogram[gap] || 0) + 1;
  }
  const next = prng(0x51dcaf3);
  let denseCases = 0;
  for (let i = 0; i < 300; i++) {
    const n = 1 + next()%5;
    const size = 1 << (2*n);
    const count = 1 + next()%Math.min(size,18);
    const set = new Set();
    while (set.size < count) set.add(next()%size);
    const labels = [...set], coeffs = labels.map(() => (next()%5)+1);
    const structural = independentOracle(labels,n);
    for (const fn of Object.values(methods)) sameSpace(structural,fn(labels,n));
    const exact = checkDense(labels,coeffs,n);
    for (const u of exact.keys()) assert.equal(structural.reduce(u),0);
    denseCases++;
  }
  const special = checkDense([0,1,2,3],[1,1,1,-1],2);
  assert.deepEqual([...special],[[0,4]]);
  const examples = [];
  for (let d = 2; d <= 7; d++) {
    const {n,labels,coeffs} = dirac(d);
    const gram = d <= 3 ? checkDense(labels,coeffs,n) : exactGram(labels,coeffs,n);
    assert.equal(gram.size, d+1);
    assert.equal(gram.get(0),2*d);
    for (let i = 0; i < d; i++) assert.equal(gram.get(1 << (d+i)),-2);
    const counts = Array(d+1).fill(0);
    for (let k = 0; k < (1 << d); k++) {
      let eigenvalue = 0;
      for (const [u,value] of gram) eigenvalue += parity((u >>> d) & k) ? -value : value;
      let weight = 0;
      for (let t = k; t; t &= t-1) weight++;
      assert.equal(eigenvalue,4*weight);
      counts[weight] += 1 << d;
    }
    examples.push({d, matrixSize:1 << n, affineRank:affine(labels).rank,
      gramRank:pairScan(labels,n).rank, squaredSingularValueMultiplicities:counts});
  }
  return {exhaustiveSupports:65536, affineMinusStructuralHistogram:histogram, denseCases,
    accidentalCancellation:{labels:[0,1,2,3],coeffs:[1,1,1,-1],gram:[...special]},dirac:examples};
}

// Orthogonal Clifford changes of coordinates (H, CNOT), plus a shared
// translation, preserve q(u xor v). Input order is seeded and shuffled.
function hide(labels,n,next,tracking) {
  let out = [...labels];
  const signs = new Int8Array(labels.length).fill(1);
  for (let t = 0; t < 5*n; t++) {
    const a = next()%n, b = (a + 1 + next()%(n-1))%n;
    if (next() & 1) {
      out = out.map((u,i) => {
        if ((u & (u >>> n)) & (1 << a)) signs[i] *= -1;
        const bit = ((u >>> a) ^ (u >>> (a+n))) & 1;
        return u ^ (bit << a) ^ (bit << (a+n));
      });
    } else {
      out = out.map(u => u ^ (((u >>> a)&1) << b) ^ (((u >>> (n+b))&1) << (n+a)));
    }
  }
  const shift = next()% (1 << (2*n));
  if (tracking) out.forEach((u,i) => tracking.set(u ^ shift,
    {source:labels[i],sign:parity((shift >>> n) & u) ? -signs[i] : signs[i]}));
  return shuffle(out.map(u => u ^ shift),next);
}
function workloads(seed) {
  const next = prng(seed);
  const n = 14, rows = [];
  for (const m of [64,256,1024,2048]) {
    const random = new Set();
    while (random.size < m) random.add(next()%(1 << (2*n)));
    rows.push({family:'uniform', n, labels:[...random]});
    // Disjoint 6- and 7-site registers, plus one skew tag at site 13.
    const left = new Set(), right = new Set();
    while (left.size < m/2 || right.size < m/2) {
      if (left.size < m/2) {
        const x = next()%64, z = next()%64;
        if (!parity(x & z)) left.add(x | (z << n));
      }
      if (right.size < m/2) {
        const x = next()%128, z = next()%128;
        if (!parity(x & z)) right.add((x << 6) | (z << (n+6)) | (1 << 13) | (1 << (n+13)));
      }
    }
    rows.push({family:'two-register', n, labels:hide([...left,...right],n,next)});
    const bank = [];
    for (let port = 0; port < 4; port++) {
      const gamma = (1 << port) | (((1 << port)-1) << n);
      const taps = new Set();
      while (taps.size < m/4) taps.add(next()%1024);
      for (const tap of taps) bank.push(gamma | (tap << 4));
    }
    rows.push({family:'four-filter', n, labels:hide(bank,n,next)});
  }
  const chain = [];
  for (let i = 0; i < n; i++) {
    chain.push(1 << i);
    if (i+1 < n) chain.push(3 << (i+n));
  }
  rows.push({family:'open-Ising', n, labels:shuffle(chain,next)});
  rows.push({family:'Dirac-7', ...dirac(7)});
  return rows;
}
function median(xs) {
  const sorted = [...xs].sort((a,b) => a-b);
  return sorted[Math.floor(sorted.length/2)];
}
function benchmark(methods) {
  const results = [];
  for (const seed of [20261202,731,941]) {
    for (const {family,n,labels} of workloads(seed)) {
      const d = affine(labels).rank, oracle = pairScan(labels,n);
      const names = Object.keys(methods).filter(name => name !== 'walsh' || d <= 18);
      const samples = Object.fromEntries(names.map(name => [name, []]));
      const batches = {};
      for (const name of names) {
        sameSpace(oracle,methods[name](labels,n));
        let batch = 1;
        while (true) {
          const start = performance.now();
          for (let i = 0; i < batch; i++) methods[name](labels,n);
          if (performance.now()-start >= 3 || batch >= 256) break;
          batch *= 2;
        }
        batches[name] = batch;
      }
      const order = prng(seed+labels.length);
      for (let repeat = 0; repeat < 7; repeat++) {
        for (const name of shuffle([...names],order)) {
          const start = performance.now();
          for (let i = 0; i < batches[name]; i++) methods[name](labels,n);
          samples[name].push((performance.now()-start)/batches[name]);
        }
      }
      results.push({seed,family,n,m:labels.length,affineRank:d,gramRank:oracle.rank,
        batches,medianMs:Object.fromEntries(names.map(k => [k,median(samples[k])])),samplesMs:samples});
    }
  }
  return results;
}
function measure(fn, batch) {
  for (let i = 0; i < 3; i++) fn();
  const samples = [];
  for (let j = 0; j < 11; j++) {
    const start = performance.now();
    for (let i = 0; i < batch; i++) fn();
    samples.push((performance.now()-start)/batch);
  }
  return {medianMs:median(samples),samplesMs:samples,batch};
}
function spectralExperiment() {
  const denseFixtures = [], runs = [];
  for (const seed of [71,331,991]) {
    const next = prng(seed);
    for (const dataBits of [2,4,6,10]) {
      const ports = dataBits < 4 ? 2 : 4, n = ports + dataBits, size = 1 << dataBits;
      const raw = [], tracking = new Map();
      for (let port = 0; port < ports; port++) {
        const gamma = (1 << port) | (((1 << port)-1) << n);
        const selected = shuffle(Array.from({length:size},(_,i) => i),next).slice(0,size/2+1);
        for (const tap of selected) raw.push(gamma | (tap << ports));
      }
      const labels = hide(raw,n,next,tracking);
      const coeffs = labels.map(() => (next()%7)+1);
      // Classical filter-bank oracle knows the hidden channels and basis.
      const oracleSlots = labels.map(u => {
        const {source,sign} = tracking.get(u);
        return {port:31-Math.clz32(source & ((1 << ports)-1)),tap:(source >>> ports) & (size-1),sign};
      });
      function knownLayout() {
        const filters = Array.from({length:ports},() => new Float64Array(size));
        const values = new Float64Array(size);
        oracleSlots.forEach(({port,tap,sign},i) => { filters[port][tap] = sign*coeffs[i]; });
        for (const f of filters) {
          walsh(f);
          for (let k = 0; k < size; k++) values[k] += f[k]*f[k];
        }
        return values;
      }
      const build = () => spectrumPlan(labels,n);
      const plan = build();
      assert.equal(plan.multiplicity,1 << ports);
      const values = [...plan.evaluate(coeffs)].sort((a,b) => a-b);
      assert.deepEqual(values,[...knownLayout()].sort((a,b) => a-b));
      if (n <= 10) denseFixtures.push({seed,n,labels,coeffs,values,multiplicity:plan.multiplicity});
      runs.push({seed,n,m:labels.length,rank:plan.rank,groups:plan.groups,multiplicity:plan.multiplicity,
        build:measure(build,16),evaluate:measure(() => plan.evaluate(coeffs),64),
        knownLayout:measure(knownLayout,64),cold:measure(() => build().evaluate(coeffs),16)});
    }
  }
  const h2Labels = [0,4,8,12,3,15];
  // Table I at R=0.75 angstrom, scaled by 10000; YY = -P(3,3).
  const h2Coeffs = [2252,3435,-4347,5716,910,-910];
  const h2Gram = checkDense(h2Labels,h2Coeffs,2);
  const hydrogen = {source:'https://arxiv.org/pdf/1512.06860',n:2,labels:h2Labels,
    coeffsTimes10000:h2Coeffs,gram:[...h2Gram],affineRank:affine(h2Labels).rank,
    structuralRank:adaptive(h2Labels,2).rank,actualRank:span([...h2Gram.keys()]).rank,
    walshEligible:spectrumPlan(h2Labels,2)!==null};
  // Realification in interleaved real/imaginary coordinates of
  // [[a+ib,c+id],[-c+id,a-ib]]. Labels represent I, b, -c, d.
  const symbols = [1,-2,3,4], alamoutiLabels = [0,13,10,7];
  const realCoeffs = [1,-2,-3,4];
  const alamoutiPlan = spectrumPlan(alamoutiLabels,2);
  assert.deepEqual([...checkDense(alamoutiLabels,realCoeffs,2)],[[0,30]]);
  assert.deepEqual([...alamoutiPlan.evaluate(realCoeffs)],[30]);
  const alamouti = {symbols,labels:alamoutiLabels,realCoeffs,rank:alamoutiPlan.rank,
    squaredSpectrum:[30],multiplicity:alamoutiPlan.multiplicity};
  const base = dirac(7), stress = [];
  for (const extra of [0,1 << 12,1 | (1 << (base.n+8))]) {
    const labels = [...base.labels,extra];
    assert.equal(new Set(labels).size,labels.length);
    const s = adaptive(labels,base.n);
    sameSpace(s,skeleton(labels,base.n));
    stress.push({extra,rank:s.rank,walshEligible:spectrumPlan(labels,base.n)!==null});
  }
  return {runs,denseFixtures,hydrogen,alamouti,oneExtraDiracTerm:stress};
}
const firstPass = process.argv.includes('--phase1');
const methods = {pairs:pairScan,bitGraph,walsh:xorTransform,skeleton};
if (!firstPass) Object.assign(methods,{fastPairs,cliqueScan,adaptive,packed});
const validations = validate(methods);
const benchmarks = benchmark(methods);
const output = {environment:{node:process.version, platform:platform(), release:release(), arch:arch(),
  cpu:cpus()[0].model},validations,benchmarks};
if (!firstPass) output.spectral = spectralExperiment();
const destination = process.argv.slice(2).find(a => !a.startsWith('--')) ||
  fileURLToPath(new URL(firstPass ? './phase1.json' : './results.json',import.meta.url));
writeFileSync(destination, JSON.stringify(output,null,2)+'\n');
console.log(JSON.stringify(validations));
for (const row of benchmarks.filter(r => r.seed === 20261202)) {
  console.log(row.family,row.m,row.affineRank,row.gramRank,JSON.stringify(row.medianMs));
}
