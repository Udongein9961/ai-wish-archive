import assert from 'node:assert/strict';
import {performance} from 'node:perf_hooks';
import {cpus} from 'node:os';
import {writeFileSync} from 'node:fs';
import {random,parity} from './fourth.mjs';

export function sites(mask,n) {return Array.from({length:n},(_,i)=>i).filter(i=>mask&(1<<i));}
export function energies(n,edges) {
  return Int32Array.from({length:2**n},(_,x)=>edges.reduce((s,[u,v,j])=>
    s+j*(1-2*parity(x&((1<<u)|(1<<v)))),0));
}
export function makeGraph(n,seed) {
  const rand=random(seed), part=n>>1, edges=[[0,part,1]];
  for(let a=0;a<part;a++) for(let b=part;b<n;b++) if((a||b!==part)&&rand()%5!==0)
    edges.push([a,b,(1+rand()%3)*(rand()%2?1:-1)]);
  return edges;
}
export function flipped(edges) {return edges.map(([u,v,w],i)=>[u,v,i?w:-w]);}
function cut(edges,mask) {
  return edges.filter(([u,v])=>parity(mask&((1<<u)|(1<<v))));
}
function possible(n,edges,mask) {
  const [u,v]=edges[0];
  if(!parity(mask&((1<<u)|(1<<v)))) return false;
  const adj=Array.from({length:n},()=>[]);
  for(const [i,[a,b]] of edges.entries()) if(i&&parity(mask&((1<<a)|(1<<b)))) {
    adj[a].push(b); adj[b].push(a);
  }
  const stack=[u], seen=new Set(stack);
  while(stack.length) for(const a of adj[stack.pop()]) {
    if(a===v) return true;
    if(!seen.has(a)){seen.add(a);stack.push(a);}
  }
  return false;
}
// Numerators over 2^n. Index j denotes cos(2jt), also T_j(cos(2t)).
function hist(E,F,p,mass) {
  const d=new Int32Array(mass+1);
  for(let x=0;x<E.length;x++) {
    d[Math.abs(E[x]-E[x^p])/2]++;
    d[Math.abs(F[x]-F[x^p])/2]--;
  }
  return d;
}
function cutHistogram(n,edges,mask,mass) {
  const selected=sites(mask,n), other=sites(((1<<n)-1)^mask,n), d=new Int32Array(mass+1);
  const matrix=selected.map(()=>new Int32Array(other.length));
  const active=cut(edges,mask);
  for(let [u,v,w] of active) {
    if(!(mask&(1<<u))) [u,v]=[v,u];
    matrix[selected.indexOf(u)][other.indexOf(v)]=w;
  }
  const [u,v,w]=edges[0], i0=selected.indexOf((mask&(1<<u))?u:v);
  const j0=other.indexOf((mask&(1<<u))?v:u);
  for(let x=0;x<(1<<(selected.length-1));x++) {
    const f=new Int32Array(other.length);
    for(let i=0;i<selected.length;i++) for(let j=0;j<f.length;j++)
      f[j]+=(x&(1<<i)?-1:1)*matrix[i][j];
    for(const sense of [1,-1]) {
      if(sense===-1) f[j0]-=2*w*(x&(1<<i0)?-1:1);
      let h=Int32Array.of(1),span=0;
      for(const field of f) {
        const z=Math.abs(field), next=new Int32Array(h.length+2*z);
        for(let k=0;k<h.length;k++) {next[k]+=h[k]; next[k+2*z]+=h[k];}
        h=next; span+=z;
      }
      for(let k=0;k<h.length;k++) d[Math.abs(k-span)]+=2*sense*h[k];
    }
  }
  return d;
}
const EPS=0.0002;
function series(d,n,s,pct) {
  const a=(1-2*pct/100)**(2*s)/2**n;
  const terms=Array.from(d,(v,j)=>[v*a,2*j]).filter(([v])=>v);
  const curvature=terms.reduce((v,[c,w])=>v+Math.abs(c)*w*w,0);
  return {value:t=>Math.abs(terms.reduce((v,[c,w])=>v+c*Math.cos(w*t),0)),curvature};
}
// Max |f| on an interval is at most max(|f(endpoints)|)+sup|f''|*h^2/8.
function maximize(f,T,floor=0) {
  let best=0,time=0;
  function test(t) {const v=f.value(t); if(v>best){best=v;time=t;} return v;}
  function refine(l,r,a,b) {
    if(Math.max(a,b)+f.curvature*(r-l)**2/8<=Math.max(best,floor)+EPS) return;
    const middle=(l+r)/2,c=test(middle);
    refine(l,middle,a,c);refine(middle,r,c,b);
  }
  const samples=Array.from({length:9},(_,j)=>test(T*j/8));
  for(let j=0;j<8;j++) refine(T*j/8,T*(j+1)/8,samples[j],samples[j+1]);
  return {best,time};
}
function allMasks(n,k) {
  // Enumerate only masks within the budget.
  const out=[];
  function grow(p,start,size) {
    if(size) out.push(p);
    if(size===k) return;
    for(let j=start;j<n;j++) grow(p|(1<<j),j+1,size+1);
  }
  grow(0,0,0); return out;
}
// Exact Bernstein hull of the entire time window. x=(b+(q-b)z)/q, z in [0,1].
// Keep integer control points with a common denominator. Midpoint subdivision
// and bounds on absolute extrema never invoke transcendental functions.
function choose(n) {
  const c=[[1n]];
  for(let i=1;i<=n;i++) c.push(Array.from({length:i+1},(_,j)=>(c[i-1][j-1]??0n)+(c[i-1][j]??0n)));
  return c;
}
function bezier(d,n,size,pct,b,q) {
  let m=d.length-1;
  while(m>0&&!d[m]) m--;
  const Q=BigInt(q),B=BigInt(b),D=Q-B, poly=Array(m+1).fill(0n);
  let prev=[], t=[1n];
  for(let j=0;j<=m;j++) {
    const scale=BigInt(d[j])*Q**BigInt(m-j);
    for(let i=0;i<t.length;i++) poly[i]+=t[i]*scale;
    const next=Array(t.length+1).fill(0n);
    for(let i=0;i<t.length;i++) {next[i]+=2n*B*t[i];next[i+1]+=2n*D*t[i];}
    for(let i=0;i<prev.length;i++) next[i]-=Q*Q*prev[i];
    prev=t;t=j===0?[B,D]:next;
  }
  const c=choose(m), fac=c.reduce((s,_,i)=>i?s*BigInt(i):s,1n);
  const noise=BigInt(100-2*pct)**BigInt(2*size);
  const control=poly.map((_,j)=>noise*poly.slice(0,j+1).reduce((s,v,i)=>s+v*c[j][i]*(fac/c[m][i]),0n));
  const den=fac*Q**BigInt(m)*(1n<<BigInt(n))*100n**BigInt(2*size);
  return {control,den};
}
const units=1000000n, abs=x=>x<0n?-x:x;
function exactPeak({control,den}) {
  let lower=0n, upper=0n;
  function visit(c,d) {
    for(const e of [c[0],c.at(-1)]) {const v=abs(e)*units/d;if(v>lower)lower=v;}
    const cap=(c.reduce((s,v)=>abs(v)>s?abs(v):s,0n)*units+d-1n)/d;
    if(cap<=lower+10n){if(cap>upper) upper=cap;return;}
    let row=c, l=[],r=[];
    while(row.length) {
      const shift=BigInt(row.length-1);
      l.push(row[0]<<shift);r.push(row.at(-1)<<shift);
      row=row.slice(1).map((x,i)=>x+row[i]);
    }
    const dd=d<<BigInt(c.length-1);visit(l,dd);visit(r.reverse(),dd);
  }
  visit(control,den);
  return [Number(lower)/Number(units),Number(upper)/Number(units)];
}
function rationalMean(d,n,size,pct,x) {
  const q=1n<<20n, b=BigInt(x);
  let a=1n, c=b, denom=1n, sum=BigInt(d[0]);
  for(let j=1;j<d.length;j++) {
    sum=sum*q+BigInt(d[j])*c; denom*=q;
    [a,c]=[c,2n*b*c-q*q*a];
  }
  const numerator=sum*BigInt(100-2*pct)**BigInt(2*size);
  denom*=100n**BigInt(2*size)*(1n<<BigInt(n));
  return [numerator,denom];
}
function snapSignal(d,n,size,pct,x) {
  const [num,den]=rationalMean(d,n,size,pct,x);
  return Number(abs(num)*units/den)/Number(units);
}
export {allMasks, possible, maximize, hist, snapSignal};
// A different finite-shot objective: least-favourable equal-prior Bayes error
// on a single unknown device. Verify the two final designs with integer binomials.
function riskExample(row,N) {
  const {n,k,edges,pct,b,q}=row.spec,E=energies(n,edges),F=energies(n,flipped(edges));
  const mass=edges.reduce((s,e)=>s+Math.abs(e[2]),0),bin=choose(N)[N];
  function laws(mask) {
    return [E,F].map(en=>{
      const h=new Int32Array(mass+1);
      for(let x=0;x<en.length;x++) h[Math.abs(en[x]-en[x^mask])/2]++;
      return h;
    });
  }
  function exact(mask,x) {
    const pair=laws(mask).map(h=>rationalMean(h,n,sites(mask,n).length,pct,x));
    const [a,b]=pair.map(v=>v[0]).sort((a,b)=>a<b?-1:1),den=pair[0][1];
    const mult=10n**12n, gap=Number((b-a)*mult/den)/1e12;
    if((b-a)*100n<=den)return {mask,x,gap,risk:[0.5,0.5]};
    const D=400n*den,P=200n*(den+a)+den,Q=200n*(den+b)-den;
    let sum=0n;
    for(let i=0;i<=N;i++){
      const p=P**BigInt(i)*(D-P)**BigInt(N-i),q=Q**BigInt(i)*(D-Q)**BigInt(N-i);
      sum+=bin[i]*(p<q?p:q);
    }
    const base=2n*D**BigInt(N);
    return {mask,x,gap,risk:[Number(sum*mult/base)/1e12,Number((sum*mult+base-1n)/base)/1e12]};
  }
  const original=exact(row.recommended.mask,row.recommended.xNumerator);
  assert.ok(Math.abs(original.gap-row.recommended.certifiedGapLower)<1.1e-6);
  if(original.risk[0]<1e-8)return null;
  for(const mask of allMasks(n,k)){
    if(!possible(n,edges,mask))continue;
    const pair=laws(mask),scale=(1-2*pct/100)**(2*sites(mask,n).length)/E.length;
    const grid=Array.from({length:65},(_,j)=>Math.round(2**20*(b/q+(1-b/q)*j/64)));
    if(mask===original.mask)for(let j=-16;j<=16;j++)grid.push(original.x+128*j);
    for(const x of grid){
      if(x<2**20*b/q||x>2**20)continue;
      const theta=Math.acos(x/2**20);
      const mean=pair.map(h=>h.reduce((v,m,i)=>v+m*Math.cos(i*theta),0)*scale).sort((a,b)=>a-b);
      const p=(1+mean[0]+0.005)/2,other=(1+mean[1]-0.005)/2;
      if(p>=other||mean[1]-mean[0]>=original.gap-1e-7)continue;
      let risk=0;
      for(let i=0;i<=N;i++)risk+=Number(bin[i])*Math.min(p**i*(1-p)**(N-i),other**i*(1-other)**(N-i))/2;
      if(risk<original.risk[0]*0.999){
        const alternate=exact(mask,x);
        assert.ok(alternate.risk[1]<original.risk[0]&&alternate.gap<original.gap);
        return {spec:row.spec,N,original,alternate};
      }
    }
  }
  return null;
}
export function selectWindowProbe({n,k,edges,T,pct},mode='cut') {
  assert.ok(Number.isInteger(n)&&n>=2&&n<=28&&Number.isInteger(k)&&k>=1&&k<=n);
  assert.ok(T>=0&&Number.isFinite(T)&&pct>=0&&pct<=50&&['all','pruned','cut'].includes(mode));
  const start=performance.now(), masks=allMasks(n,k),mass=edges.reduce((s,e)=>s+Math.abs(e[2]),0);
  const useSpectrum=mode!=='cut', e=useSpectrum?energies(n,edges):null,f=useSpectrum?energies(n,flipped(edges)):null;
  let result={best:0,time:0,mask:masks[0]},kept=0;
  for(const mask of masks) {
    if(mode!=='all'&&!possible(n,edges,mask)) continue;
    kept++;
    const d=useSpectrum?hist(e,f,mask,mass):cutHistogram(n,edges,mask,mass);
    const val=maximize(series(d,n,sites(mask,n).length,pct),T,result.best);
    if(val.best>result.best) result={...val,mask};
  }
  return {...result,kept,ms:performance.now()-start};
}
function run(spec) {
  const {n,k,edges,b,q,pct}=spec,T=Math.acos(b/q)/2;
  const masks=allMasks(n,k), mass=edges.reduce((s,e)=>s+Math.abs(e[2]),0);
  const E=energies(n,edges),F=energies(n,flipped(edges)), refs=[];
  for(const mask of masks) {
    const d=hist(E,F,mask,mass),size=sites(mask,n).length;
    const active=possible(n,edges,mask);
    if(active) assert.deepEqual(cutHistogram(n,edges,mask,mass),d);
    else assert.ok(d.every(v=>v===0));
    const [lo,hi]=exactPeak(bezier(d,n,size,pct,b,q));
    refs.push({mask,lo,hi});
  }
  const optLo=Math.max(...refs.map(r=>r.lo)),optHi=Math.max(...refs.map(r=>r.hi));
  const timings={all:[],pruned:[],cut:[]};
  let best;
  for(let r=-1;r<5;r++) for(let j=0;j<3;j++){
    const method=Object.keys(timings)[(3+j+r)%3], result=selectWindowProbe({n,k,edges,T,pct},method);
    assert.ok(result.best>=optLo-EPS-1e-10 && result.best<=optHi+1e-10);
    if(r>=0)timings[method].push(result.ms);
    if(method==='cut')best=result;
  }
  const ranking=refs.map(r=>{
    const d=hist(E,F,r.mask,mass), lead=Math.abs(d.reduce((s,v,i)=>s+v*i**4,0));
    return {...r,lead:lead*(1-2*pct/100)**(2*sites(r.mask,n).length)};
  }).sort((x,y)=>y.lead-x.lead||x.mask-y.mask);
  const topFour=ranking.slice(0,4).reduce((a,r)=>r.lo>a.lo?r:a);
  const randomMean=refs.reduce((s,r)=>s+(r.lo+r.hi)/2,0)/refs.length;
  const N=1000,drift=0.005;
  const x=Math.min(2**20,Math.max(Math.ceil(b*2**20/q),Math.round(Math.cos(2*best.time)*2**20)));
  const measuredTime=Math.acos(x/2**20)/2, size=sites(best.mask,n).length;
  const certified=snapSignal(hist(E,F,best.mask,mass),n,size,pct,x);
  assert.ok(optHi-certified<=EPS+0.00003);
  const effective=Math.max(0,certified-2*drift);
  const required=effective?Math.ceil(8*Math.log(20)/effective**2):null;
  const visibility=(1-2*pct/100)**(2*size);
  const means=[E,F].map(e=>e.reduce((sum,h,i)=>sum+Math.cos((h-e[i^best.mask])*measuredTime),0)*visibility/e.length).sort((a,b)=>a-b);
  // Monte Carlo for N independent binary shots of the unknown model; take
  // the adverse drift on either side of the nominal midpoint.
  const rand=random(5101+spec.seed),mid=(means[0]+means[1])/2,errors=[0,0],trials=400;
  for(const h of [0,1]) {
    const prob=Math.min(1,Math.max(0,(1+means[h]+(h?-drift:drift))/2));
    for(let r=0;r<trials;r++) {
      let plus=0;for(let i=0;i<N;i++) if(rand()/2**32<prob)plus++;
      if(Number(2*plus/N-1>mid)!==h)errors[h]++;
    }
  }
  return {spec,T,maskCount:masks.length,kept:best.kept,returned:best,exactOpt:[optLo,optHi],
    recommended:{mask:best.mask,sites:sites(best.mask,n),xNumerator:x,xDenominator:2**20,time:measuredTime,certifiedGapLower:certified,means},
    simulation:{N,trialsPerHypothesis:trials,errors,drift},
    leadingOnly:ranking[0],topFour,randomMean,requiredShots:required,passes:required!==null&&required<=N,
    timings,medians:Object.fromEntries(Object.entries(timings).map(([s,v])=>[s,v.toSorted((a,b)=>a-b)[2]]))};
}
if(import.meta.main) {
  const rows=[];
  for(const [n,k,seed] of [[6,3,401],[8,3,410],[10,3,917],[12,3,122],[10,4,405],[8,2,52]]) {
    const edges=makeGraph(n,seed);
    for(const [b,q,pct] of [[31,32,2],[1,2,2],[-1,2,8],...(seed===401?[[1,2,0],[1,2,15]]:[])]) {
      const row=run({n,k,seed,edges,b,q,pct});rows.push(row);
      console.log(n,seed,b,q,pct,row.exactOpt,row.returned.mask,row.leadingOnly.lo,row.randomMean,row.medians);
    }
  }
  let riskCounter=null;
  for(const N of [2,8,32]){
    for(const row of rows){riskCounter=riskExample(row,N);if(riskCounter)break;}
    if(riskCounter)break;
  }
  let extraRiskCases=0;
  for(let seed=710;!riskCounter&&seed<758;seed++){
    const n=6,k=3,edges=makeGraph(n,seed),b=1,q=3,pct=2,T=Math.acos(b/q)/2;
    const pick=selectWindowProbe({n,k,edges,T,pct}),x=Math.max(Math.ceil(b*2**20/q),Math.round(Math.cos(2*pick.time)*2**20));
    const E=energies(n,edges),F=energies(n,flipped(edges)),mass=edges.reduce((s,e)=>s+Math.abs(e[2]),0);
    const lower=snapSignal(hist(E,F,pick.mask,mass),n,sites(pick.mask,n).length,pct,x);
    const row={spec:{n,k,seed,edges,b,q,pct},recommended:{mask:pick.mask,xNumerator:x,certifiedGapLower:lower}};
    extraRiskCases++;riskCounter=riskExample(row,2);
    if(riskCounter){
      riskCounter.optUpper=Math.max(...allMasks(n,k).map(mask=>exactPeak(bezier(hist(E,F,mask,mass),n,sites(mask,n).length,pct,b,q))[1]));
    }
  }
  writeFileSync(new URL('window-results.json',import.meta.url),JSON.stringify({cpu:cpus()[0].model,node:process.version,EPS,rows,riskCounter,extraRiskCases},null,2));
}
