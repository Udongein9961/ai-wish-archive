import assert from 'node:assert/strict';
import {writeFileSync} from 'node:fs';
import {parity,random} from './fourth.mjs';

// For a specified probe, deleting the target edge and running BFS on its cut
// gives the first potentially observable derivative order.
function cycleOrder(n,edges,target,flip) {
  const [u,v]=edges[target];
  if(((flip>>>u) & 1)===((flip>>>v) & 1)) return Infinity;
  const adj=Array.from({length:n},()=>[]);
  for(const [k,[a,b]] of edges.entries()) if(k!==target && parity(flip&((1<<a)|(1<<b)))) {
    adj[a].push(b); adj[b].push(a);
  }
  const distance=Array(n).fill(Infinity), queue=[u]; distance[u]=0;
  for(let k=0;k<queue.length;k++) {
    const a=queue[k];
    for(const b of adj[a]) if(distance[b]===Infinity) {
      distance[b]=distance[a]+1;
      if(b===v) return 1+distance[b];
      queue.push(b);
    }
  }
  return Infinity;
}
function energies(n,edges,w) {
  return Array.from({length:1<<n},(_,x)=>edges.reduce(
    (s,[a,b],i)=>s+w[i]*(1-2*parity(x&((1<<a)|(1<<b)))),0));
}
function gapHistogram(E,flip,mass) {
  const out=new Int32Array(4*mass+1);
  for(let x=0;x<E.length;x++) out[2*mass+E[x]-E[x^flip]]++;
  return out;
}
function observedOrder(E,F,flip,mass,n) {
  const a=gapHistogram(E,flip,mass), b=gapHistogram(F,flip,mass);
  if(a.every((v,i)=>v===b[i])) return Infinity;
  for(let k=2;k<=n;k+=2) {
    let diff=0;
    for(let i=0;i<a.length;i++) diff+=(a[i]-b[i])*(i-2*mass)**k;
    assert.ok(Number.isSafeInteger(diff));
    if(diff) return k;
  }
  throw Error('distinct spectra with no distinguishing moment within the predicted range');
}
function allEdges(n) {
  const out=[];
  for(let a=0;a<n;a++) for(let b=0;b<a;b++) out.push([a,b]);
  return out;
}
const counts={graphs:0,targets:0,probeCases:0,blind:0,fourth:0,sixth:0};
function check(n,edges,w) {
  const E=energies(n,edges,w), mass=w.reduce((a,b)=>a+b,0);
  counts.graphs++;
  for(let j=0;j<edges.length;j++) {
    counts.targets++;
    const v=w.slice(); v[j]*=-1;
    const F=energies(n,edges,v);
    let minGrade=Infinity, earliest=Infinity;
    for(let flip=0;flip<1<<n;flip++) {
      const theory=cycleOrder(n,edges,j,flip), actual=observedOrder(E,F,flip,mass,n);
      assert.equal(actual,theory);
      counts.probeCases++;
      if(actual===Infinity) counts.blind++;
      else {
        if(actual===4) counts.fourth++; else {assert.equal(actual,6); counts.sixth++;}
        let grade=0; for(let x=flip;x;x&=x-1) grade++;
        minGrade=Math.min(minGrade,grade); earliest=Math.min(earliest,actual);
      }
    }
    assert.equal(minGrade,earliest/2);
  }
}
const five=allEdges(5);
for(let g=0;g<1<<five.length;g++) {
  const edges=five.filter((_,i)=>g&(1<<i));
  check(5,edges,edges.map(()=>1));
}
const next=random(4811), six=allEdges(6);
for(let g=0;g<48;g++) {
  const edges=six.filter(()=>next()%3!==0);
  check(6,edges,edges.map(()=>1+next()%2));
}
const ring=Array.from({length:6},(_,i)=>[i,(i+1)%6]);
check(6,ring,[1,1,2,1,2,1]);
// Equal-magnitude signed background on K_2,3: the two target-containing
// four-cycles have opposite sign and cancel for the cut with all six edges.
const edges=[[0,2],[1,2],[0,3],[1,3],[0,4],[1,4]];
const E=energies(5,edges,[1,1,1,1,1,-1]);
const F=energies(5,edges,[-1,1,1,1,1,-1]);
assert.equal(cycleOrder(5,edges,0,3),4);
assert.deepEqual(gapHistogram(E,3,6),gapHistogram(F,3,6));
// The two branch products still have equal absolute value (1*6 and 2*3).
// Their higher even moments differ, so cancellation can postpone observability.
const weights=[1,1,1,6,2,-3], reversed=weights.slice(); reversed[0]*=-1;
const first=energies(5,edges,weights), second=energies(5,edges,reversed);
assert.equal(observedOrder(first,second,3,14,6),6);
const moments=[first,second].map(e=>[2,4,6].map(k=>
  e.reduce((s,v,x)=>s+(v-e[x^3])**k,0)/e.length));
const report={counts,signedCounterexample:{edges,probeFlips:[0,1],target:0,identicalGapHistograms:true},
  delayed:{weights,afterFlip:reversed,moments,firstDifference:6}};
console.log(JSON.stringify(report,null,2));
writeFileSync(new URL('probe-cycle-results.json',import.meta.url),JSON.stringify(report,null,2)+'\n');
