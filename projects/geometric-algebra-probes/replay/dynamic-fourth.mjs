import assert from 'node:assert/strict';
import {performance} from 'node:perf_hooks';
import {cpus} from 'node:os';
import {writeFileSync} from 'node:fs';
import {spawnSync} from 'node:child_process';
import {fileURLToPath} from 'node:url';
import {parity,sign,quartics,makeHamiltonian,paths,spectrum,mutableMarginal,walsh,random,shuffled,matrixOracle} from './fourth.mjs';

// An edge is a pair of distinct commuting terms. Bucket by product support.
function topology(h,reverse=true) {
  const {a,prefix}=h, m=a.length, buckets=new Map(), edges=[];
  const adjacent=Array.from({length:m},()=>[]);
  for(let i=0;i<m;i++) for(let j=0;j<i;j++) if(!parity(a[i]&a[j])) {
    const t=a[i]^a[j];
    if(!buckets.has(t)) buckets.set(t,[]);
    const bucket=buckets.get(t);
    const e={i,j,t,s:sign(prefix[i],a[j]),bucket};
    bucket.push(e); edges.push(e);
    if(reverse) {adjacent[i].push(e); adjacent[j].push(e);}
  }
  const collisions=adjacent.map(row=>row.filter(e=>e.bucket.length>1));
  return {edges,buckets,adjacent,collisions};
}
// Full rebuild reuses the same precomputed pair signs and grouping as delta updates.
function rebuild(h,graph) {
  const {a,w}=h, mass=w.reduce((v,x)=>v+x*x,0);
  const c=w.map(x=>x*mass), g=new Map();
  for(const [t,bucket] of graph.buckets) {
    let b=0;
    for(const e of bucket) b+=2*e.s*w[e.i]*w[e.j];
    if(!b) continue;
    g.set(t,-12*b*b);
    for(const e of bucket) {
      c[e.i]+=e.s*w[e.j]*b;
      c[e.j]+=e.s*w[e.i]*b;
    }
  }
  for(let i=0;i<a.length;i++) g.set(a[i],(g.get(a[i])??0)+16*w[i]*c[i]);
  return g;
}
function deltaEngine(h,graph,add) {
  const {w,a}=h;
  let mass=w.reduce((s,v)=>s+v*v,0);
  const changes=new Map();
  function collect(t,v) {if(v) changes.set(t,(changes.get(t)??0)+v);}
  return (i,value)=>{
    const old=w[i], delta=value-old;
    if(!delta) return;
    const du=value*value-old*old;
    if(du) {
      mass+=du;
      for(let j=0;j<w.length;j++) collect(a[j],16*w[j]*w[j]*du);
      collect(a[i],16*du*mass);
    }
    for(const e of du ? graph.adjacent[i] : graph.collisions[i]) {
      const j=e.i===i ? e.j : e.i;
      const base=du*w[j]*w[j];
      collect(a[i],32*base); collect(a[j],32*base); collect(e.t,-48*base);
      const productChange=e.s*delta*w[j];
      if(!productChange) continue;
      let cross=0;
      for(const f of e.bucket) if(f!==e) {
        const term=productChange*f.s*w[f.i]*w[f.j];
        cross+=term;
        collect(a[f.i],32*term); collect(a[f.j],32*term);
      }
      collect(a[i],32*cross); collect(a[j],32*cross); collect(e.t,-96*cross);
    }
    for(const [t,v] of changes) if(v) add(t,v);
    changes.clear(); w[i]=value;
  };
}
function tightScan(keys,values,p) {
  let total=0;
  for(let k=0;k<keys.length;k++) total+=parity(p&keys[k])*values[k];
  return total;
}
function prepare(original,n,method) {
  const h={...original,w:original.w.slice()};
  if(method==='paths') return {set:(i,v)=>{h.w[i]=v;},query:p=>paths(h,p)};
  const direct=method.endsWith('Scan'), useWalsh=method.endsWith('Walsh');
  const incremental=method.startsWith('delta');
  const graph=topology(h,incremental);
  let query, writer;
  // The unchanged support permits reusing the packed layout even across full rebuilds.
  const keys=direct ? Int32Array.from(new Set([...graph.buckets.keys(),...h.a])) : null;
  const slots=direct && incremental ? new Map(Array.from(keys,(t,i)=>[t,i])) : null;
  const values=direct ? new Float64Array(keys.length) : null;
  function reset() {
    const g=rebuild(h,graph);
    if(useWalsh) {query=walsh(g,n); return;}
    if(direct) {
      for(let j=0;j<keys.length;j++) values[j]=g.get(keys[j])??0;
      query=p=>tightScan(keys,values,p);
      writer=(t,v)=>{values[slots.get(t)]+=v;};
    } else {
      const table=mutableMarginal(n);
      for(const [t,v] of g) if(v) table.add(t,v);
      query=table.query; writer=table.add;
    }
  }
  if(incremental) reset();
  const set=incremental ? deltaEngine(h,graph,writer) : (i,v)=>{
    if(v!==h.w[i]) { h.w[i]=v; reset(); }
  };
  return {set,query:p=>{if(!query) reset(); return query(p);}};
}
function verify() {
  const universe=quartics(8);
  let matrixValues=0;
  for(const seed of [7,81,193]) {
    const next=random(seed), a=shuffled(universe,next).slice(0,24);
    const h=makeHamiltonian(a,a.map(()=>next()%5-2)), w=h.w.slice();
    const methods=['deltaScan','deltaIndex','rebuildIndex','rebuildWalsh'].map(s=>prepare(h,8,s));
    const edits=[[0,0],[0,0],[0,3],[0,-3],[0,h.w[0]],...Array.from({length:15},()=>[next()%24,next()%7-3])];
    for(const [i,v] of edits) {
      w[i]=v;
      const oracle=matrixOracle({...h,w},8);
      for(const candidate of methods) candidate.set(i,v);
      for(const p of universe) {
        const expected=oracle(p); matrixValues++;
        for(const candidate of methods) assert.equal(candidate.query(p),expected);
      }
    }
  }
  return matrixValues;
}
// Six commuting quartics. In occupation space each blade is -Z_i Z_(i+1).
function ringCertificate() {
  const n=14, a=Array.from({length:6},(_,j)=>(3<<(2*j))|(3<<(2*((j+1)%6))));
  const p=(1<<0)|(1<<4)|(1<<8)|(1<<12);
  function energies(last) {
    return Array.from({length:128},(_,x)=>a.reduce((sum,_,i)=>{
      const disagree=((x>>>i)^(x>>>((i+1)%6)))&1;
      return sum+(i===5 ? last : 1)*(2*disagree-1);
    },0));
  }
  function moment(E,p,k) {
    let flip=0;
    for(let i=0;i<7;i++) flip|=parity(p&(3<<(2*i)))<<i;
    return E.reduce((sum,v,x)=>sum+(v-E[x^flip])**k,0)/128;
  }
  const pair=[1,-1].map(last=>makeHamiltonian(a,[1,1,1,1,1,last]));
  const E=[energies(1),energies(-1)];
  const graph=topology(pair[0]);
  assert.ok(graph.collisions.every(edges=>edges.length===0));
  for(const probe of quartics(n)) {
    const x=moment(E[0],probe,4);
    assert.equal(x,moment(E[1],probe,4));
    for(const h of pair) assert.equal(x,paths(h,probe));
    assert.equal(moment(E[0],probe,2),moment(E[1],probe,2));
  }
  const sixth=E.map(e=>moment(e,p,6));
  assert.equal(sixth[0]-sixth[1],92160);
  return {n,a,p,probes:quartics(n).length,sixth};
}
function longRingCertificate() {
  const sites=12, dim=1<<sites;
  const gaps=[];
  for(const last of [1,-1]) {
    const energies=Int8Array.from({length:dim},(_,x)=>{
      let E=0;
      for(let j=0;j<sites;j++) {
        const opposite=((x>>>j)^(x>>>((j+1)%sites)))&1;
        E+=(2*opposite-1)*(j===sites-1 ? last : 1);
      }
      return E;
    });
    const cache=new Map();
    gaps.push(flip=>{
      if(!cache.has(flip)) {
        const histogram=new Int32Array(4*sites+1);
        for(let x=0;x<dim;x++) histogram[2*sites+energies[x]-energies[x^flip]]++;
        cache.set(flip,histogram);
      }
      return cache.get(flip);
    });
  }
  const quartic=quartics(2*sites);
  for(const p of quartic) {
    let flip=0;
    for(let j=0;j<sites;j++) flip|=parity(p&(3<<(2*j)))<<j;
    assert.deepEqual(gaps[0](flip),gaps[1](flip));
  }
  // Probe has one Majorana on each of the six even-numbered sites.
  const flip=0x555;
  const echo=gaps.map(get=>{
    const h=get(flip);
    let sum=0;
    for(const [slot,count] of h.entries()) if(count) {
      const diff=slot-2*sites;
      assert.equal(Math.abs(diff)%4,0);
      sum+=count*(Math.abs(diff)%8 ? -1 : 1);
    }
    return sum/dim;
  });
  assert.deepEqual(echo,[1,-1]);
  return {sites,quarticHistograms:quartic.length,states:dim,probeSites:[0,2,4,6,8,10],echoAtPiOver4:echo};
}
function dataset(n,m,kind,seed,steps,batch) {
  const next=random(seed), all=quartics(n), a=shuffled(all,next).slice(0,m);
  const h=makeHamiltonian(a,a.map(()=>next()%2 ? 1 : -1)), w=h.w.slice();
  const edits=[];
  for(let k=0;k<steps;k++) {
    const i=next()%m;
    let v=-w[i];
    if(kind==='mixed' && k%2===0) {
      do {v=next()%5-2;} while(v===w[i] || v===-w[i]);
    }
    w[i]=v;
    edits.push({i,v,probes:shuffled(all,next).slice(0,batch)});
  }
  const graph=topology(h);
  return {h,edits,graphStats:{edges:graph.edges.length,products:graph.buckets.size,
    maxBucket:Math.max(...Array.from(graph.buckets.values(),b=>b.length)),
    collisionPairs:Array.from(graph.buckets.values()).reduce((s,b)=>s+b.length*(b.length-1)/2,0),
    invisibleSites:graph.collisions.filter(row=>!row.length).length}};
}
function benchmark(n,m,kind,steps,batch,seed) {
  const {h,edits,graphStats}=dataset(n,m,kind,seed,steps,batch);
  const w=h.w.slice(), reference=[];
  for(const {i,v,probes} of edits) {
    w[i]=v;
    const g=spectrum({...h,w}), keys=Int32Array.from(g.keys()), values=Float64Array.from(g.values());
    const row=probes.map(p=>tightScan(keys,values,p));
    assert.equal(row[0],paths({...h,w},probes[0]));
    reference.push(...row);
  }
  const methods=['deltaScan','deltaIndex','rebuildScan','rebuildIndex'];
  if(n<=16) methods.push('rebuildWalsh');
  if(batch===1) methods.push('paths');
  const samples=Object.fromEntries(methods.map(s=>[s,[]]));
  for(let r=-1;r<5;r++) for(let j=0;j<methods.length;j++) {
    const method=methods[(j+r+methods.length)%methods.length];
    const start=performance.now(), state=prepare(h,n,method), ready=performance.now();
    let update=0, query=0;
    const trace=[];
    for(const {i,v,probes} of edits) {
      const t=performance.now(); state.set(i,v); const u=performance.now();
      for(const p of probes) trace.push(state.query(p));
      const end=performance.now(); update+=u-t; query+=end-u;
    }
    const total=performance.now()-start;
    assert.deepEqual(trace,reference);
    if(r>=0) samples[method].push({init:ready-start,update,query,total});
  }
  const medians=Object.fromEntries(methods.map(s=>[s,Object.fromEntries(
    ['init','update','query','total'].map(k=>[k,samples[s].map(v=>v[k]).toSorted((a,b)=>a-b)[2]]))]));
  console.log(n,m,kind,batch,JSON.stringify(Object.fromEntries(methods.map(s=>[s,+medians[s].total.toFixed(3)]))));
  return {n,m,kind,steps,batch,seed,graphStats,medians,samples};
}
function memoryCase(n,m,method) {
  const {h}=dataset(n,m,'flip',1,1,4301+n);
  function used() {global.gc(); const u=process.memoryUsage(); return u.heapUsed+u.arrayBuffers;}
  const start=used(), state=prepare(h,n,method);
  state.query(h.a[0]);
  const delta=used()-start;
  state.query(h.a[1]); // Keep the full query state alive through measurement.
  return delta;
}
if(process.argv[2]==='--heap-case') {
  console.log(memoryCase(Number(process.argv[3]),Number(process.argv[4]),process.argv[5]));
  process.exit(0);
}
const certificate={matrixValues:verify(),ring:ringCertificate(),longRing:longRingCertificate()};
if(process.argv.includes('--verify')) console.log(JSON.stringify(certificate,null,2));
else {
  const cases=[[10,180,'mixed',24,64],[12,160,'flip',24,64],[12,160,'mixed',24,64],[30,180,'flip',32,1],
    [30,180,'flip',32,128],[30,180,'mixed',32,128],[30,30,'flip',32,16],
    [30,180,'mixed',32,128,7311]];
  const rows=cases.map(([n,m,kind,steps,batch,seed=4301+n])=>benchmark(n,m,kind,steps,batch,seed));
  const memory=[];
  for(const [n,m] of [[10,180],[30,180]]) for(const method of ['deltaScan','deltaIndex','rebuildIndex',...(n===10?['rebuildWalsh']:[])]) {
    const result=spawnSync(process.execPath,['--expose-gc',fileURLToPath(import.meta.url),'--heap-case',String(n),String(m),method],{encoding:'utf8',windowsHide:true});
    if(result.status!==0) throw Error(result.stderr || String(result.error));
    memory.push({n,m,method,retainedBytes:Number(result.stdout.trim())});
  }
  writeFileSync(new URL('dynamic-results.json',import.meta.url),JSON.stringify({
    node:process.version,cpu:cpus()[0].model,certificate,rows,memory
  },null,2)+'\n');
}
