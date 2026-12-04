import assert from 'node:assert/strict';
import {writeFileSync,readFileSync} from 'node:fs';
import {tf,toggle,moments,denseMoments,rationalTimeBounds,eig} from './transverse-probes.mjs';

// Independent computational-basis recurrence in each spectator-sector pair.
// Store matrices of integers for ad_H^k(P); alternating Hermitian phases do
// not affect the Frobenius norm. P is an X mask.
function sectorMoments(n,edges,fields,probe,depth) {
  const active=fields.map((v,i)=>v?i:-1).filter(i=>i>=0);
  const passive=Array.from({length:n},(_,i)=>i).filter(i=>!active.includes(i));
  function embed(bits,sites) {return sites.reduce((x,s,i)=>x|(((bits>>i)&1)<<s),0);}
  function pack(bits,sites) {return sites.reduce((x,s,i)=>x|(((bits>>s)&1)<<i),0);}
  const d=1<<active.length,flip=pack(probe,active),totals=Array(depth).fill(0n);
  const transverse=active.map(i=>BigInt(fields[i]));
  const energy=x=>BigInt(edges.reduce((sum,[a,b,w])=>sum+((((x>>a)^(x>>b))&1)?-w:w),0));
  for(let s=0;s<(1<<passive.length);s++){
    const states=Array.from({length:d},(_,a)=>embed(a,active)|embed(s,passive));
    const left=states.map(energy),right=states.map(x=>energy(x^embed(pack(probe,passive),passive)));
    let matrix=Array.from({length:d*d},(_,k)=>BigInt(((k%d)^flip)===Math.floor(k/d)));
    for(let j=0;j<depth;j++){
      const next=Array(d*d);
      for(let a=0;a<d;a++)for(let b=0;b<d;b++){
        const k=a*d+b;
        let value=(left[a]-right[b])*matrix[k];
        for(let i=0;i<active.length;i++){
          const bit=1<<i;
          value+=transverse[i]*(matrix[(a^bit)*d+b]-matrix[a*d+(b^bit)]);
        }
        next[k]=value;
        totals[j]+=value*value;
      }
      matrix=next;
    }
  }
  const dimension=BigInt(1<<n);
  return totals.map(v=>{assert.equal(v%dimension,0n);return v/dimension;});
}

function witness(length,nonuniform=false){
  const b=2+length,n=b+3;
  const edges=[[0,1,1],[1,2,1],[2,0,1],...Array.from({length},(_,i)=>[2+i,3+i,1]),
               [b,b+1,1],[b+1,b+2,1],[b+2,b,1]];
  const fields=Array.from({length:n},(_,i)=>i>=2&&i<=b?1:0);
  if(nonuniform){
    edges.forEach((e,i)=>e[2]=[1,-2,3,-1][i%4]);
    for(let i=2;i<=b;i++)fields[i]=i%3===0?-2:3;
  }
  const flipped=edges.map(([a,b,w],i)=>[a,b,i===0?-w:w]);
  const p=1|(1<<(b+1)),order=8+4*length,depth=order/2,h=tf(edges,fields);
  const plus=moments(n,h,p,0,depth),minus=moments(n,toggle(h),p,0,depth);
  assert.deepEqual(plus,sectorMoments(n,edges,fields,p,depth));
  assert.deepEqual(minus,sectorMoments(n,flipped,fields,p,depth));
  if(length===1){
    assert.deepEqual(plus,denseMoments(n,h,p,0,depth));
    assert.deepEqual(minus,denseMoments(n,toggle(h),p,0,depth));
  }
  const diff=plus.map((v,i)=>v-minus[i]);
  assert.ok(diff.slice(0,-1).every(v=>v===0n));
  assert.notEqual(diff.at(-1),0n);
  const factor=edges.reduce((v,e,i)=>v*BigInt(e[2])**(i>=3&&i<3+length?2n:1n),1n)
                *fields.reduce((v,g)=>g?v*BigInt(g)**2n:v,1n);
  return {length,n,probe:p,order,edges,fields,delta:diff.map(String),factor:String(factor)};
}
const rows=[];
for(let length=1;length<=4;length++){
  const unit=witness(length),weighted=witness(length,true);
  assert.equal(BigInt(weighted.delta.at(-1)),BigInt(unit.delta.at(-1))*BigInt(weighted.factor));
  rows.push(unit,weighted);
}
function cutVertexCheck() {
  const edges=rows[0].edges,n=6;
  const flipped=edges.map(([a,b,w],i)=>[a,b,i===0?-w:w]);
  let maxDeletionGap=0,checks=0;
  for(const u of [2,3]){
    const g=[1,-.75,1.25,-.5,.25,1.];
    g[u]=0;
    const models=[edges,flipped].map(e=>eig(n,e,g));
    // Include local Z and Y factors alongside all possible X flip sets.
    for(let p=0;p<64;p++) for(const z of [0,11,36]){
      const curves=models.map(f=>f(p,z));
      for(const t of [0.25,0.75,1.25]){
        maxDeletionGap=Math.max(maxDeletionGap,Math.abs(curves[0](t)-curves[1](t)));checks++;
      }
    }
  }
  assert.ok(maxDeletionGap<1e-12);
  const scale=4,scaled=edges.map(([a,b,w])=>[a,b,scale*w]);
  const h=tf(scaled,[0,0,1,1,0,0]);  // both bridge endpoint fields are 1/4
  const plus=rationalTimeBounds(6,h,17,0,3,16,32),minus=rationalTimeBounds(6,toggle(h),17,0,3,16,32);
  const units=x=>Math.round(x*1e12);
  const exactDelta=[units(plus[0])-units(minus[1]),units(plus[1])-units(minus[0])];
  assert.ok(exactDelta[0]>0||exactDelta[1]<0);
  assert.ok(Math.max(...exactDelta.map(Math.abs))*1e-12<2*(2*(.75*.25)**2)**2);
  // An even target-side cycle still responds with a field-free articulation.
  const even=[[0,1,1],[1,2,1],[2,3,1],[3,0,1],[3,4,1]];
  const square=tf(even,[0,0,0,0,1]),p=5;
  const a=denseMoments(5,square,p,0,2),b=denseMoments(5,toggle(square),p,0,2);
  assert.notEqual(a[1],b[1]);
  return {checks,maxDeletionGap,probe:17,t:0.75,g:0.25,deltaUnits1e12:exactDelta,
          evenBranch:{edges:even,probe:p,deltaFourth:String(a[1]-b[1])}};
}
const cutVertex=cutVertexCheck();
const file=new URL('separator-moment-results.json',import.meta.url);
if(process.argv.includes('--verify')){
  const saved=JSON.parse(readFileSync(file,'utf8'));
  assert.deepEqual(rows,saved.rows);
  assert.deepEqual(cutVertex.deltaUnits1e12,saved.cutVertex.deltaUnits1e12);
  assert.deepEqual(cutVertex.evenBranch,saved.cutVertex.evenBranch);
}else{
  writeFileSync(file,JSON.stringify({node:process.version,rows,cutVertex},null,2));
}
console.log(rows.filter((_,i)=>i%2===0).map(r=>[r.length,r.order,r.delta.at(-1)]));
