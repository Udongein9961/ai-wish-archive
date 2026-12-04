import assert from 'node:assert/strict';
import {writeFileSync} from 'node:fs';
import {random} from './fourth.mjs';

// Graph is simple, bipartite and has nonzero integer weights. Edge 0 is the
// target. Each row [u,v,w] is oriented from the left to the right colour class.
function otherPath(n,edges) {
  const [source,sink]=edges[0], adj=Array.from({length:n},()=>[]);
  for(const [u,v] of edges.slice(1)) {adj[u].push(v); adj[v].push(u);}
  const pred=new Int32Array(n).fill(-1), queue=[source]; pred[source]=source;
  for(let k=0;k<queue.length;k++) for(const v of adj[queue[k]]) if(pred[v]===-1) {
    pred[v]=queue[k]; queue.push(v);
  }
  if(pred[sink]===-1) return [];
  const path=[sink];
  while(path.at(-1)!==source) path.push(pred[path.at(-1)]);
  return path.reverse();
}
function subsetDesign(n,edges) {
  const path=otherPath(n,edges);
  if(!path.length) return {order:null,sites:[],tested:0};
  const [source,sink]=edges[0], base=path.filter((_,i)=>i%2===0);
  const removable=path.filter((_,i)=>i%2===1 && i<path.length-1);
  let tested=0;
  function test(removed) {
    tested++;
    const sites=[...base,...removed], selected=new Set(sites);
    // The target component contains selected left and unselected right sites.
    const cut=edges.slice(1).filter(([u,v])=>selected.has(u)&&!selected.has(v));
    let sums=Array(n).fill(0n); sums[source]=1n;
    for(let k=1;k<path.length;k++) {
      const out=Array(n).fill(0n);
      for(const [u,v,w] of cut) {out[v]+=BigInt(w)*sums[u]; out[u]+=BigInt(w)*sums[v];}
      sums=out;
    }
    return sums[sink] ? {order:path.length,sites,tested} : null;
  }
  // Enumerate removals by increasing size; the guaranteed bound is |path|-1.
  function search(chosen,start,remaining) {
    if(!remaining) return test(chosen);
    for(let i=start;i<=removable.length-remaining;i++) {
      chosen.push(removable[i]);
      const found=search(chosen,i+1,remaining-1);
      chosen.pop();
      if(found) return found;
    }
    return null;
  }
  for(let size=0;size<=removable.length;size++) {
    const found=search([],0,size);
    if(found) return found;
  }
  throw Error('no witness on a target cycle');
}
// On a shortest alternative path there is exactly one retained left site
// at each even distance. Each two-edge section can vary independently.
function design(n,edges) {
  const path=otherPath(n,edges);
  if(!path.length) return {order:null,sites:[]};
  const base=path.filter((_,i)=>i%2===0), sites=base.slice();
  const neighbors=new Map(base.map(u=>[u,new Map()]));
  for(const [u,v,w] of edges.slice(1)) neighbors.get(u)?.set(v,BigInt(w));
  for(let i=0;i+1<base.length;i++) {
    const left=neighbors.get(base[i]), right=neighbors.get(base[i+1]);
    let sum=0n;
    for(const [v,w] of left) if(right.has(v)) sum+=w*right.get(v);
    if(!sum) sites.push(path[2*i+1]);
  }
  return {order:path.length,sites};
}
function spectrum(n,edges) {
  const states=1<<n, mass=edges.reduce((s,[,,w])=>s+Math.abs(w),0);
  const plus=new Int32Array(states),minus=new Int32Array(states);
  for(let x=0;x<states;x++) {
    for(const [u,v,w] of edges) plus[x]+=(((x>>>u)^(x>>>v))&1) ? -w : w;
    const [u,v,w]=edges[0];
    minus[x]=plus[x]-2*w*(1-2*(((x>>>u)^(x>>>v))&1));
  }
  return {plus,minus,mass};
}
function observed({plus,minus,mass},sites) {
  const mask=sites.reduce((s,i)=>s|(1<<i),0);
  const diff=new Int32Array(2*mass+1);
  for(let x=0;x<plus.length;x++) {
    diff[Math.abs(plus[x]-plus[x^mask])]++;
    diff[Math.abs(minus[x]-minus[x^mask])]--;
  }
  const terms=Array.from(diff,(v,i)=>[BigInt(v),BigInt(i)**2n]).filter(([v])=>v);
  if(!terms.length) return null;
  for(let r=1;r<terms.length;r++) {
    let sum=0n;
    for(const term of terms) {term[0]*=term[1]; sum+=term[0];}
    if(sum) return 2*r;
  }
  throw Error('invalid histogram');
}
function twinCycle(length) {
  let n=0;
  const layers=Array.from({length},(_,i)=>(i===0||i===length-1) ? [n++] : [n++,n++]);
  const edges=[[layers[0][0],layers.at(-1)[0],1]];
  for(let i=0;i<length-1;i++) for(const [j,u] of layers[i].entries()) for(const v of layers[i+1])
    edges.push(i%2 ? [v,u,1-2*j] : [u,v,1-2*j]);
  return {n,edges,layers};
}
function testTwins(length) {
  const {n,edges,layers}=twinCycle(length), E=spectrum(n,edges), witness=design(n,edges);
  assert.equal(witness.order,length); assert.equal(witness.sites.length,length-1);
  assert.equal(observed(E,witness.sites),length);
  // Check the claimed switching/permutation symmetry on every basis state.
  for(let i=1;i<length-1;i++) {
    const [a,b]=layers[i], toggle=(1<<a)|(1<<b);
    const suffix=layers.slice(i+1).flat().reduce((s,v)=>s|(1<<v),0);
    for(let x=0;x<E.plus.length;x++) {
      const swapped=(((x>>>a)^(x>>>b))&1) ? x^toggle : x;
      assert.equal(E.plus[x],E.minus[swapped^suffix]);
    }
  }
  let exhaustive=null;
  if(n<=10) {
    let minimum=n, visible=0;
    for(let mask=0;mask<1<<n;mask++) {
      const sites=Array.from({length:n},(_,i)=>i).filter(i=>mask&(1<<i));
      const order=observed(E,sites);
      if(order!==null) {minimum=Math.min(minimum,sites.length); visible++; assert.equal(order,length);}
    }
    exhaustive={minimum,visible,probes:1<<n}; assert.equal(minimum,length-1);
  }
  return {length,n,witness,exhaustive};
}
export {design};
if(import.meta.main) run();
function run() {
  const counts={tested:0,bridges:0,visible:0,extraSites:0};
  function check(n,edges) {
    counts.tested++;
    const d=design(n,edges), E=spectrum(n,edges);
    const searched=subsetDesign(n,edges);
    assert.equal(d.order,searched.order);
    assert.equal(d.sites.length,searched.sites.length);
    if(d.order===null) {
      counts.bridges++;
      // Flipping precisely all left sites activates every edge.
      assert.equal(observed(E,[...new Set(edges.map(e=>e[0]))]),null);
    } else {
      counts.visible++; if(d.sites.length>d.order/2) counts.extraSites++;
      assert.ok(d.sites.length<=d.order-1); assert.equal(observed(E,d.sites),d.order);
    }
  }
  // All zero/positive/negative configurations in 3x3, fixed positive target.
  for(let code=0;code<3**8;code++) {
    let v=code;
    const edges=[[0,3,1]];
    for(let i=0;i<3;i++) for(let j=0;j<3;j++) if(i||j) {
      const w=v%3-1; v=Math.floor(v/3);
      if(w) edges.push([i,3+j,w]);
    }
    check(6,edges);
  }
  const next=random(62201);
  for(let g=0;g<160;g++) {
    const edges=[[0,4,1]];
    for(let i=0;i<4;i++) for(let j=0;j<5;j++) if(i||j) {
      const w=Number(next()%7)-3;
      if(w) edges.push([i,4+j,w]);
    }
    check(9,edges);
  }
  const twins=[4,6,8].map(testTwins);
  const scaling=[];
  for(const length of [12,20,28,128,512]) {
    const {n,edges}=twinCycle(length), d=design(n,edges);
    assert.equal(d.sites.length,length-1); assert.equal(d.order,length);
    const searched=length<=28 ? subsetDesign(n,edges) : null;
    if(searched) assert.equal(searched.sites.length,d.sites.length);
    scaling.push({length,n,edges:edges.length,sites:d.sites.length,
      localSums:length/2-1,subsetsTested:searched?.tested??null});
  }
  const report={counts,twins,scaling};
  console.log(JSON.stringify(report,null,2));
  writeFileSync(new URL('signed-design-results.json',import.meta.url),JSON.stringify(report,null,2)+'\n');
}
