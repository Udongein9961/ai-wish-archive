import assert from 'node:assert/strict';
import {performance} from 'node:perf_hooks';
import {cpus} from 'node:os';
import {writeFileSync} from 'node:fs';
import {parity,random} from './fourth.mjs';
import {energies,flipped,makeGraph} from './window-probes.mjs';

function pop(x){let v=0;while(x){x&=x-1;v++;}return v;}
// Hermitian Pauli W(x,z)=i^|x&z| X^x Z^z. A term is [x,z,real weight].
function tf(edges,fields) {
  return [...edges.map(([a,b,w])=>[0,(1<<a)|(1<<b),w]),
    ...fields.flatMap((w,i)=>w?[[1<<i,0,w]]:[])];
}
function toggle(h,index=0){return h.map(([x,z,w],i)=>[x,z,i===index?-w:w]);}
function moments(n,h,px,pz,depth) {
  const low=(1<<n)-1, out=[];
  let layer=new Map([[px|(pz<<n),1n]]);
  const terms=h.map(([x,z,w])=>({x,z,key:x|(z<<n),y:pop(x&z),w:2n*BigInt(w)}));
  for(let k=0;k<depth;k++){
    const next=new Map();
    for(const [key,v] of layer) {
      const x=key&low,z=key>>>n,y=pop(x&z);
      for(const a of terms) if(parity((a.x&z)^(a.z&x))) {
        const phase=a.y+y-pop((x^a.x)&(z^a.z))-1+2*parity(a.z&x);
        const dest=key^a.key, value=(next.get(dest)??0n)+((phase&2)?-a.w:a.w)*v;
        if(value) next.set(dest,value); else next.delete(dest);
      }
    }
    layer=next;
    out.push(Array.from(layer.values()).reduce((s,v)=>s+v*v,0n));
  }
  return out;
}
// Independent Gaussian-integer matrix recursion; direct computational-basis action.
function densePauli(n,x,z) {
  const d=1<<n,M=Array(2*d*d).fill(0n);
  for(let j=0;j<d;j++) {
    let phase=0;
    for(let b=0;b<n;b++) {
      const bit=1<<b;
      if(z&bit) phase+=((j&bit)?2:0)+((x&bit)?1:0);
    }
    M[2*((j^x)*d+j)+(phase&1)]=(phase&2)?-1n:1n;
  }
  return M;
}
function denseMoments(n,h,x,z,depth) {
  const d=1<<n,H=Array(2*d*d).fill(0n);
  for(const [a,b,w] of h) {
    const M=densePauli(n,a,b);
    M.forEach((v,i)=>{H[i]+=BigInt(w)*v;});
  }
  const nonzero=[];
  for(let i=0;i<d;i++)for(let j=0;j<d;j++) {
    const p=2*(i*d+j);if(H[p]||H[p+1])nonzero.push([i,j,H[p],H[p+1]]);
  }
  const out=[];let M=densePauli(n,x,z);
  for(let k=0;k<depth;k++){
    const next=Array(M.length).fill(0n);
    for(const [i,j,r,s] of nonzero)for(let l=0;l<d;l++) {
      const a=2*(j*d+l),b=2*(l*d+i),c=2*(i*d+l),e=2*(l*d+j);
      // [H,M]/i: multiply products by -i.
      next[c]+=r*M[a+1]+s*M[a];next[c+1]-=r*M[a]-s*M[a+1];
      next[e]-=r*M[b+1]+s*M[b];next[e+1]+=r*M[b]-s*M[b+1];
    }
    M=next;const norm=M.reduce((v,x)=>v+x*x,0n);
    assert.equal(norm%BigInt(d),0n);out.push(norm/BigInt(d));
  }
  return out;
}
function difference(a,b) {const i=a.findIndex((x,i)=>x!==b[i]);return i===-1?null:2*(i+1);}
function completeOrder(n,h,x,z) {
  const walk=firstWalk(n,h,x,z);
  if(!walk.order)return null;
  if(walk.derivative)return walk.order;
  // The difference of two normalized spectral measures on squared gaps has
  // at most d(d-1)+1 atoms including zero. Its zeroth moment already vanishes.
  const d=1<<n,limit=d*(d-1);
  return difference(moments(n,h,x,z,limit),moments(n,toggle(h),x,z,limit));
}
// Exact linear dependencies for the small general-Pauli certificates. Brute
// force computes the minimum weight; span membership alone is polynomial.
function relation(n,h,real) {
  const labels=h.map(([x,z])=>x|(z<<n)|(1<<(2*n))|((real?parity(x&z):0)<<(2*n+1)));
  let best=Infinity;
  for(let mask=1;mask<1<<h.length;mask+=2) {
    if(pop(mask)>=best)continue;
    let sum=0;for(let i=0;i<h.length;i++)if(mask&(1<<i))sum^=labels[i];
    if(!sum) best=pop(mask);
  }
  return Number.isFinite(best)?best:null;
}
function spanBlind(n,h) {
  const pivots=new Map();
  function reduce(x) {
    while(x) {
      const b=31-Math.clz32(x);
      if(!pivots.has(b)) break;
      x^=pivots.get(b);
    }
    return x;
  }
  const columns=h.map(([x,z])=>x|(z<<n)|(1<<(2*n))|(parity(x&z)<<(2*n+1)));
  for(const c of columns.slice(1)) {
    const r=reduce(c);if(r)pivots.set(31-Math.clz32(r),r);
  }
  return reduce(columns[0])!==0;
}
// A closed even commutator walk distinguishes a term sign only when that
// term occurs oddly. Lift the active Pauli component by both parity bits.
function firstWalk(n,h,x,z) {
  const low=(1<<n)-1,start=(x|(z<<n))*4,target=start+2,seen=new Set([start]);
  const terms=h.map(([a,b,w],i)=>({a,b,y:pop(a&b),key:a|(b<<n),v:2n*BigInt(w),toggle:i===0?3:1}));
  let front=new Map([[start,1n]]),d=0;
  while(front.size) {
    const next=new Map();d++;
    for(const [state,value] of front) {
      const key=state>>>2,px=key&low,pz=key>>>n;
      for(const t of terms) if(parity((px&t.b)^(pz&t.a))) {
        const dest=(key^t.key)*4+((state&3)^t.toggle);
        if(seen.has(dest))continue;
        const phase=t.y+pop(px&pz)-pop((px^t.a)&(pz^t.b))-1+2*parity(t.b&px);
        next.set(dest,(next.get(dest)??0n)+value*((phase&2)?-t.v:t.v));
      }
    }
    if(next.has(target))return {order:d,derivative:2n*next.get(target),visited:seen.size+next.size};
    for(const s of next.keys())seen.add(s);
    front=next;
  }
  return {order:null,derivative:0n,visited:seen.size};
}
// Full real-symmetric Jacobi diagonalization for TFIM finite-time reference.
function eig(n,edges,fields,verify=true) {
  const d=1<<n, E=energies(n,edges), H=Array.from(E,(v,i)=>Float64Array.from({length:d},(_,j)=>
    i===j?v:((i^j)&((i^j)-1))===0?fields[31-Math.clz32(i^j)]:0));
  const original=H.map(r=>r.slice()),V=H.map((_,i)=>Float64Array.from({length:d},(_,j)=>Number(i===j)));
  for(let sweep=0;sweep<100;sweep++) {
    let largest=0;
    for(let a=0;a<d;a++)for(let b=a+1;b<d;b++) {
      const v=H[a][b];largest=Math.max(largest,Math.abs(v));if(Math.abs(v)<1e-14)continue;
      const angle=0.5*Math.atan2(2*v,H[b][b]-H[a][a]),c=Math.cos(angle),s=Math.sin(angle);
      const aa=H[a][a],bb=H[b][b];
      H[a][a]=c*c*aa-2*s*c*v+s*s*bb;H[b][b]=s*s*aa+2*s*c*v+c*c*bb;
      H[a][b]=0;H[b][a]=0;
      for(let k=0;k<d;k++) {
        if(k!==a&&k!==b){
          const l=H[k][a],r=H[k][b];
          H[a][k]=H[k][a]=c*l-s*r;H[b][k]=H[k][b]=s*l+c*r;
        }
        const l=V[k][a],r=V[k][b];V[k][a]=c*l-s*r;V[k][b]=s*l+c*r;
      }
    }
    if(largest<2e-14)break;
  }
  const values=H.map((r,i)=>r[i]);let residual=0,orthogonal=0;
  if(verify)for(let i=0;i<d;i++)for(let j=0;j<d;j++){
    let v=0,u=0;for(let k=0;k<d;k++){v+=original[i][k]*V[k][j];u+=V[k][i]*V[k][j];}
    residual=Math.max(residual,Math.abs(v-values[j]*V[i][j]));
    orthogonal=Math.max(orthogonal,Math.abs(u-Number(i===j)));
  }
  assert.ok(residual<1e-10&&orthogonal<1e-10);
  return (p,z=0)=>{
    const terms=[];
    for(let a=0;a<d;a++)for(let b=a;b<d;b++){
      let v=0;for(let j=0;j<d;j++)v+=(parity(z&j)?-1:1)*V[j^p][a]*V[j][b];
      terms.push([values[a]-values[b],v*v/d*(a===b?1:2)]);
    }
    return t=>terms.reduce((v,[gap,w])=>v+w*Math.cos(gap*t),0);
  };
}
// All spectator Z's are conserved. A sector has a scalar plus g X + h Z.
function oneField(n,edges,site,g) {
  const E=energies(n,edges),bit=1<<site,d=1<<n,blocks=[];
  for(let x=0;x<d;x++) {
    const low=x&~bit,h=(E[low]-E[low|bit])/2;
    blocks[x]=[(E[low]+E[low|bit])/2,h,Math.hypot(g,h)];
  }
  return (p,z=0)=>{
    const terms=[];
    for(let x=0;x<d;x++)if(!(x&bit)){
      const [a,h,r]=blocks[x],[b,j,v]=blocks[x^p];
      const dot=r*v?(((z&bit)?-1:1)*g*g+((p&bit)?-1:1)*h*j)/(r*v):0;
      terms.push([a-b,r,v,dot]);
    }
    return t=>terms.reduce((s,[c,r,v,dot])=>s+Math.cos(c*t)*
      (Math.cos(r*t)*Math.cos(v*t)+dot*Math.sin(r*t)*Math.sin(v*t)),0)/terms.length;
  };
}
function transferredWindows() {
  const rows=[];
  for(const [n,seed] of [[4,434],[5,436],[5,437],[5,438]]) {
    const edges=makeGraph(n,seed),T=Math.PI/4,N=128,k=3;
    const pList=Array.from({length:(1<<n)-1},(_,i)=>i+1).filter(p=>pop(p)<=k);
    let original;
    for(const strength of [0,0.05,1,3]){
      const fields=Array.from({length:n},(_,i)=>strength*(i%2?1:-1));
      const positive=eig(n,edges,fields),negative=eig(n,flipped(edges),fields);
      let best={gap:-1},upper=0,transfer=0,retimed=0;
      for(const p of pList){
        const a=positive(p),b=negative(p),alpha=0.96**(2*pop(p));
        const gap=t=>alpha*Math.abs(a(t)-b(t));
        const second=4*edges.reduce((s,[u,v,w])=>s+(parity(p&((1<<u)|(1<<v)))?w*w:0),0);
        let local=0;
        for(let i=0;i<=N;i++){
          const t=T*i/N,v=gap(t);local=Math.max(local,v);
          if(v>best.gap)best={gap:v,p,t};
        }
        upper=Math.max(upper,local+alpha*(2*second)*(T/N)**2/8);
        if(original?.p===p){transfer=gap(original.t);retimed=local;}
      }
      if(!strength)original=best;
      else rows.push({n,seed,strength,best,upper,original,transfer,retimed});
    }
  }
  return rows;
}
// Lagrange bound for cos: truncating at degree 2K yields a remainder bounded
// by the (2K+2)-moment times |t|^(2K+2)/(2K+2)!. All arithmetic until the
// outward-rounded decimal endpoints is rational integer arithmetic.
function rationalTimeBounds(n,h,x,z,num,den,K) {
  const mu=[1n,...moments(n,h,x,z,K+1)],a=BigInt(num),b=BigInt(den);
  let sum=1n,base=1n;
  for(let r=1;r<=K;r++) {
    const scale=b*b*BigInt(2*r*(2*r-1)); base*=scale;
    sum=sum*scale+(r%2?-1n:1n)*mu[r]*a**BigInt(2*r);
  }
  const next=b*b*BigInt((2*K+2)*(2*K+1)),error=mu[K+1]*a**BigInt(2*K+2);
  sum*=next;base*=next;
  const units=10n**12n;
  const floor=v=>v<0n?-((-v+base-1n)/base):v/base;
  return [Number(floor((sum-error)*units))/1e12,Number(-floor((-sum-error)*units))/1e12];
}
function main(){
  const square=[[0,1,1],[1,2,1],[2,3,1],[3,0,1]],small=[];
  let screenedCases=0,oneXHits=0,survivalChecks=0;
  for(let fieldsMask=1;fieldsMask<16;fieldsMask++){
    const field=Array.from({length:4},(_,i)=>(fieldsMask>>>i)&1), h=tf(square,field);
    for(let p=1;p<16;p++){
      for(const z of pop(fieldsMask)===1?[0,fieldsMask]:[0]){
        const zeroPlus=moments(4,tf(square,[]),p,z,2),zeroMinus=moments(4,tf(flipped(square),[]),p,z,2);
        const base=difference(zeroPlus,zeroMinus);
        const a=moments(4,h,p,z,7),b=moments(4,toggle(h),p,z,7),order=difference(a,b);
        assert.equal(a[1]-b[1],zeroPlus[1]-zeroMinus[1]);
        screenedCases++;
        if(base===4){assert.equal(order,4);survivalChecks++;}
        if(base===null&&order!==null){
          if(!z && pop(fieldsMask)===1)oneXHits++;
          small.push({fieldsMask,p,z,order,targetInCut:!!parity(p&3),a:a.map(String),b:b.map(String)});
        }
      }
    }
  }
  assert.ok(small.length);
  for(const row of small){
    const h=tf(square,Array.from({length:4},(_,i)=>(row.fieldsMask>>>i)&1));
    assert.deepEqual(denseMoments(4,h,row.p,row.z,row.order/2).map(String),row.a.slice(0,row.order/2));
    assert.deepEqual(denseMoments(4,toggle(h),row.p,row.z,row.order/2).map(String),row.b.slice(0,row.order/2));
  }
  const anti=[[1,0,1],[0,1,1],[1,3,1],[0,2,1]];
  assert.equal(relation(2,anti,false),4);assert.equal(relation(2,anti,true),null);
  let checked=0, finite=0, allTime=0, delayed=0;
  const resolved={},unitSquareSingleX={visible:0,blind:0};
  for(let f=0;f<4;f++){
    const h=tf(square,Array.from({length:4},(_,i)=>Number(i===f)));
    for(let p=1;p<16;p++){
      const order=completeOrder(4,h,p,0);
      assert.equal(order,(p===5||p===10)?4:null);
      unitSquareSingleX[order?'visible':'blind']++;
    }
  }
  const walks={blind:0,extraBlind:0,sharp:0,cancel:0},examples={};
  const rand=random(30919);
  for(let trial=0;trial<60;trial++){
    const n=trial%2+2,m=5+trial%5,labels=new Set();
    while(labels.size<m)labels.add(1+rand()%((1<<(2*n))-1));
    const h=Array.from(labels,key=>[key&((1<<n)-1),key>>>n,(rand()%2?1:-1)*(1+rand()%2)]);
    const bound=relation(n,h,true);
    assert.equal(spanBlind(n,h),bound===null);
    if(bound===null)allTime++;else finite++;
    for(let k=0;k<3;k++){
      const key=1+rand()%((1<<(2*n))-1),x=key&((1<<n)-1),z=key>>>n;
      const a=moments(n,h,x,z,5),b=moments(n,toggle(h),x,z,5);
      const order=difference(a,b);
      const walk=firstWalk(n,h,x,z);
      if(walk.order===null){
        walks.blind++;
        if(bound!==null)walks.extraBlind++;
        assert.equal(order,null);
      } else {
        assert.ok(bound!==null&&walk.order>=bound);
        const depth=walk.order/2;
        const plus=depth>5?denseMoments(n,h,x,z,depth):a;
        const minus=depth>5?denseMoments(n,toggle(h),x,z,depth):b;
        assert.equal((depth%2?-1n:1n)*(plus[depth-1]-minus[depth-1]),walk.derivative);
        assert.ok(order===null||order>=walk.order);
        const key=walk.derivative?'sharp':'cancel';walks[key]++;
        if(key==='cancel'){
          const full=completeOrder(n,h,x,z),category=full===null?'all-time':String(full);
          resolved[category]=(resolved[category]??0)+1;
          const d=1<<n,depth=full===null?d*(d-1):full/2;
          assert.equal(difference(denseMoments(n,h,x,z,depth),denseMoments(n,toggle(h),x,z,depth)),full);
        }
        if(!examples[key])examples[key]={n,h,x,z,bound,firstWalk:walk.order,
          derivative:String(walk.derivative),observedThrough10:order};
      }
      assert.ok(order===null||(bound!==null&&order>=bound));
      if(bound!==null&&(order===null||order>bound))delayed++;
      assert.deepEqual(denseMoments(n,h,x,z,5),a);
      assert.deepEqual(denseMoments(n,toggle(h),x,z,5),b);checked++;
    }
  }
  let maxError=0, blockChecks=0;
  const times=[0,0.07,0.35,0.8,1.7],timings={};
  for(const n of [4,5,6]){
    const edges=makeGraph(n,431+n),pList=Array.from({length:1<<n},(_,i)=>i);
    const field=Array.from({length:n},(_,i)=>i===1?1.25:0);
    const compare=[];
    for(const h of [edges,flipped(edges)]) {
      const direct=eig(n,h,field),blocks=oneField(n,h,1,1.25);
      for(const p of pList)for(const z of [0,2]){
        const a=direct(p,z),b=blocks(p,z);
        for(const t of times){const err=Math.abs(a(t)-b(t));maxError=Math.max(maxError,err);blockChecks++;}
      }
    }
    for(let r=-1;r<5;r++) {
      const sample={};
      for(const method of r%2===0?['dense','block']:['block','dense']){
        const start=performance.now(),fn=method==='block'?oneField(n,edges,1,1.25):eig(n,edges,field,false);
        let checksum=0;for(const p of pList){const val=fn(p);for(const t of times)checksum+=val(t);}
        sample[method]=performance.now()-start;sample[method+'Sum']=checksum;
      }
      assert.ok(Math.abs(sample.denseSum-sample.blockSum)<1e-8);
      if(r>=0)compare.push(sample);
    }
    timings[n]=compare;
  }
  assert.ok(maxError<1e-10);
  const witness=small.find(r=>r.fieldsMask===1&&r.p===4&&r.z===1);
  const sigmas=[square,flipped(square)].map(e=>eig(4,e,[1,0,0,0])(4,1));
  let formulaError=0;
  for(let j=0;j<101;j++) {
    const t=j/80, expected=(Math.cos(4*t)-1)*(Math.sin(t)**2-Math.sin(Math.sqrt(5)*t)**2/5);
    formulaError=Math.max(formulaError,Math.abs(sigmas[0](t)-sigmas[1](t)-expected));
  }
  assert.ok(witness&&formulaError<1e-10);
  const transfer=transferredWindows();
  const enclosures=[];
  for(const [n,seed,fields,p,z] of [[4,0,[1,0,0,0],4,1],[4,0,[0,1,1,0],3,0],[5,438,[3,-3,3,-3,3],10,0]]){
    const edges=seed?makeGraph(n,seed):square;
    for(const graph of [edges,flipped(edges)]){
      const t=25/32,bounds=rationalTimeBounds(n,tf(graph,fields),p,z,25,32,64);
      const f=eig(n,graph,fields)(p,z)(t);
      assert.ok(bounds[1]-bounds[0]<=2.1e-12 && f>=bounds[0]-2e-14 && f<=bounds[1]+2e-14);
      enclosures.push({n,graph,fields,p,z,t,bounds,spectral:f});
    }
  }
  const summary={small,screenedCases,oneXHits,survivalChecks,unitSquareSingleX,random:{checked,finite,allTime,delayed,walks,examples,resolved},anti,blockChecks,maxError,formulaError,timings,transfer,enclosures,node:process.version,cpu:cpus()[0].model};
  writeFileSync(new URL('transverse-results.json',import.meta.url),JSON.stringify(summary,null,2));
  console.log(JSON.stringify({first:small[0],outside:small.find(r=>!r.targetInCut),witnessCount:small.length,random:summary.random,maxError}));
}
export {tf,toggle,moments,denseMoments,eig,oneField,relation,spanBlind,firstWalk,completeOrder,rationalTimeBounds};
if(import.meta.main)main();
