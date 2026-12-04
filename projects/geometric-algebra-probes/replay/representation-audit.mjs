import assert from 'node:assert/strict';
import {cpus} from 'node:os';
import {performance} from 'node:perf_hooks';
import {writeFileSync} from 'node:fs';
import {parity,quartics,random,shuffled} from './fourth.mjs';
import {denseMoments} from './transverse-probes.mjs';

function jwTools(n) {
  const q=n/2,low=(1<<q)-1;
  let lambda=low<<q;
  for(let k=1;k<q;k+=2)lambda|=1<<k;
  function map(mask){
    let key=0,weight=1;
    for(let j=0;j<n;j++)if(mask&(1<<j)){
      const k=j>>1,x=1<<k,z=x-1+((j&1)?x:0);
      if(parity((key>>>q)&x)^(parity(key&lambda)&(j&1)))weight=-weight;
      key^=x|(z<<q);
    }
    return {key,weight};
  }
  function term(mask,w) {
    const {key,weight}=map(mask),x=key&low,z=key>>>q;
    return {key,active:z|(x<<q),negative:z^(parity(key&lambda)?lambda:0),w:2n*BigInt(weight*w)};
  }
  return {map,term,q,low,lambda};
}
function bladeTerm(mask,w) {
  let negative=0;
  for(let a=mask;a;a&=a-1)negative^=(a & -a)-1;
  return {key:mask,active:mask,negative,w:2n*BigInt(w)};
}
function layer(terms,state) {
  const out=new Map();
  for(const [key,v] of state)for(const t of terms)if(parity(key&t.active)){
    const k=key^t.key, value=(out.get(k)??0n)+(parity(key&t.negative)?-t.w:t.w)*v;
    if(value)out.set(k,value);else out.delete(k);
  }
  return out;
}
function execute(n,a,w,probes,depth,pauli) {
  const jw=jwTools(n), terms=a.map((mask,i)=>pauli?jw.term(mask,w[i]):bladeTerm(mask,w[i]));
  return probes.map(p=>{
    const mapped=pauli?jw.map(p):{key:p,weight:1};
    let state=new Map([[mapped.key,BigInt(mapped.weight)]]);
    for(let k=0;k<depth;k++)state=layer(terms,state);
    return Array.from(state.values()).reduce((s,v)=>s+v*v,0n);
  });
}
function verify(n,a,w,probes,depth) {
  const jw=jwTools(n), ga=a.map((m,i)=>bladeTerm(m,w[i])),pa=a.map((m,i)=>jw.term(m,w[i]));
  let coefficients=0;
  for(const p of probes) {
    const initial=jw.map(p);
    let G=new Map([[p,1n]]),P=new Map([[initial.key,BigInt(initial.weight)]]);
    for(let k=0;k<depth;k++){
      G=layer(ga,G);P=layer(pa,P);
      assert.equal(G.size,P.size);
      for(const [key,v] of G) {
        const m=jw.map(key);assert.equal(P.get(m.key),BigInt(m.weight)*v);coefficients++;
      }
    }
  }
  if(n===8){
    const h=pa.map(t=>{
      const x=t.key&jw.low,z=t.key>>>jw.q;
      let y=0;for(let b=x&z;b;b&=b-1)y++;
      const delta=parity(t.key&jw.lambda)-y;
      assert.equal(delta%2===0,true);
      return [x,z,Number(t.w/2n)*((delta&2)?-1:1)];
    });
    const base=execute(n,a,w,probes,depth,false);
    for(const [i,p] of probes.entries()) {
      const {key}=jw.map(p);
      assert.equal(denseMoments(jw.q,h,key&jw.low,key>>>jw.q,depth).at(-1),base[i]);
    }
  }
  return coefficients;
}
const rows=[];
for(const [n,m,Q,depth] of [[8,28,12,3],[12,60,16,3],[18,80,16,2],[20,110,16,2]]){
  const rand=random(1519+n),basis=quartics(n),a=shuffled(basis,rand).slice(0,m);
  const w=a.map(()=>rand()%2?1:-1),p=shuffled(basis,rand).slice(0,Q);
  const coefficients=verify(n,a,w,p,depth),samples={majorana:[],pauli:[]};
  for(let r=-2;r<9;r++){
    let expected;
    for(const name of r%2===0?['majorana','pauli']:['pauli','majorana']){
      const start=performance.now(), result=execute(n,a,w,p,depth,name==='pauli'), ms=performance.now()-start;
      if(expected)assert.deepEqual(result,expected);expected=result;
      if(r>=0)samples[name].push(ms);
    }
  }
  const medians=Object.fromEntries(Object.entries(samples).map(([k,v])=>[k,v.toSorted((a,b)=>a-b)[4]]));
  rows.push({n,m,Q,depth,coefficients,medians,samples});
  console.log(n,coefficients,medians);
}
writeFileSync(new URL('representation-results.json',import.meta.url),JSON.stringify({node:process.version,cpu:cpus()[0].model,rows},null,2));
