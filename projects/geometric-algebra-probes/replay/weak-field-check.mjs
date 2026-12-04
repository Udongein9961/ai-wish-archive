import assert from 'node:assert/strict';
import {writeFileSync} from 'node:fs';
import {tf,toggle,eig,moments,denseMoments,rationalTimeBounds} from './transverse-probes.mjs';
import {flipped,makeGraph} from './window-probes.mjs';
import {parity,random} from './fourth.mjs';

// The connected components of the noncommutation graph are mutually commuting.
// Only components intersecting a term that does not commute with P can affect P(t).
export function probeTerms(terms,x,z) {
  const anti = (a,b,c,d) => parity((a&d)^(b&c));
  const keep = new Set();
  const stack = [];
  for(const [i,[a,b]] of terms.entries()) if(anti(x,z,a,b)) {
    keep.add(i);
    stack.push(i);
  }
  while(stack.length) {
    const [x,z] = terms[stack.pop()];
    for(const [i,[a,b]] of terms.entries()) if(!keep.has(i) && anti(x,z,a,b)) {
      keep.add(i);
      stack.push(i);
    }
  }
  return terms.filter((_,i)=>keep.has(i));
}

function checkGeneral() {
  const rand=random(981);
  let probes=0,reduced=0,overlap=0;
  for(let model=0;model<32;model++){
    const n=4,terms=[],used=new Set();
    for(let j=0;j<6;j++){
      let x,z;
      do {
        // Alternate unconstrained inputs and commuting groups sharing Z_3.
        if(model%2) {
          const pool=j%2?4:3;
          x=rand()&pool;z=(rand()&pool)|(rand()&8);
        } else {x=rand()&15;z=rand()&15;}
      } while(!(x|z)||used.has(x|(z<<n)));
      used.add(x|(z<<n));terms.push([x,z,(rand()%2?1:-1)*(1+rand()%3)]);
    }
    for(const [x,z] of [[1,0],[2,1],[0,4],[rand()&15,1]]){
      const sub=probeTerms(terms,x,z);
      if(sub.length<terms.length)reduced++;
      const support=sub.reduce((u,[a,b])=>u|a|b,0);
      if(terms.some(t=>!sub.includes(t)&&((t[0]|t[1])&support)))overlap++;
      assert.deepEqual(moments(n,sub,x,z,4),denseMoments(n,terms,x,z,4));
      probes++;
    }
  }
  return {models:32,probes,reduced,overlap,order:8};
}

function checkWeak() {
  let comparisons=0,maxEvenError=0,maxFraction=0;
  const examples=[];
  for(let seed=81;seed<93;seed++){
    const n=4+(seed%2),edges=makeGraph(n,seed);
    const fields=Array.from({length:n},(_,i)=>i===0?1/8:i===2?-1/16:(seed+i)%3-1);
    const small=fields.map((g,i)=>i===0||i===2?0:g);
    const opposite=fields.map((g,i)=>i===0?-g:g);
    const models=[edges,flipped(edges)].map(e=>[fields,small,opposite].map(f=>eig(n,e,f)));
    for(const [x,z] of [[1,0],[3,0],[4,1],[7,3]]){
      const states=models.map(rr=>rr.map(query=>query(x,z)));
      for(const t of [1/16,1/4,3/4,1.25]){
        const c=states.map(row=>row.map(value=>value(t)));
        const bound=2*t*t*(1/8**2+1/16**2);
        for(const [full,zero,opposite] of c) {
          assert.ok(Math.abs(full-zero)<=bound+1e-12);
          maxEvenError=Math.max(maxEvenError,Math.abs(full-opposite));
          maxFraction=Math.max(maxFraction,Math.abs(full-zero)/bound);
        }
        const gapChange=(c[0][0]-c[1][0])-(c[0][1]-c[1][1]);
        assert.ok(Math.abs(gapChange)<=2*bound+1e-12);comparisons++;
      }
    }
  }
  assert.ok(maxEvenError<1e-12);
  const edges=[[0,1,1],[1,2,1],[2,3,1],[3,0,1]];
  const polynomial=[];
  for(let g=0;g<=5;g++){
    const h=tf(edges,[0,g,1,0]);
    const a=moments(4,h,3,0,5),b=moments(4,toggle(h),3,0,5);
    assert.deepEqual(a,denseMoments(4,h,3,0,5));
    assert.deepEqual(b,denseMoments(4,toggle(h),3,0,5));
    const delta=a.map((v,i)=>v-b[i]);
    assert.deepEqual(delta,[0n,0n,0n,0n,860160n*BigInt(g*g)]);
    polynomial.push({g,delta:delta.map(String)});
  }
  for(const eighths of [0,1,2,4,8]){
    const h=tf(edges.map(([a,b,w])=>[a,b,8*w]),[0,eighths,8,0]);
    const a=rationalTimeBounds(4,h,3,0,3,32,32);
    const b=rationalTimeBounds(4,toggle(h),3,0,3,32,32);
    // Reconstruct outward integer endpoints in units of 10^-12.
    const unit=x=>Math.round(x*1e12);
    examples.push({g:eighths/8,t:3/4,deltaUnits:[unit(a[0])-unit(b[1]),unit(a[1])-unit(b[0])]});
  }
  return {models:12,comparisons,maxEvenError,maxFraction,polynomial,examples,units:1e-12};
}
if(import.meta.main){
  const result={node:process.version,general:checkGeneral(),weak:checkWeak()};
  writeFileSync(new URL('weak-field-results.json',import.meta.url),JSON.stringify(result,null,2));
  console.log(JSON.stringify(result));
}
