// At order 31 the doubled deviations y=2r-15 are odd. All arithmetic for
// screening uses integers; X/3 is integral since the block count is integral.
'use strict';
const assert=require('node:assert/strict');
const counts=new Int32Array(8),absLive=new Set();
let raw=0, candidates=0, signed=0, kept=0, largest=0, bound=0;
function examine(){
  const values=[];
  for(let t=0;t<8;t++) for(let j=0;j<counts[t];j++)values.push(2*t+1);
  const sum=xs=>xs.reduce((a,b)=>a+b,0);
  const A=sum(values),B=sum(values.map(z=>z*z)),C=sum(values.map(z=>z*z*z));
  let lower=-Infinity;
  for(const w of [0,1,3,5,7]){
    const H=sum(values.map(z=>Math.abs(z-w)));
    const P=sum(values.map(z=>z*Math.abs(z-w)));
    lower=Math.max(lower,2*w*B-H*A+P);
  }
  raw++;
  const baseline=30690+540*A-405*B-18*C;
  if(baseline-9*lower+A*A<0)return;
  candidates++;
  const groups=[];
  function signs(t){
    if(t<8){
      const m=counts[t],v=2*t+1;
      if(!m){signs(t+1);return;}
      for(let i=0;i<=m;i++){
        if(i)groups.push([-v,i]);
        if(i<m)groups.push([v,m-i]);
        signs(t+1);
        if(i<m)groups.pop();
        if(i)groups.pop();
      }
      return;
    }
    const X=sum(groups.map(([v,m])=>v*m));
    if(X<0||(465+X)%6 || baseline-9*lower+X*X<0)return;
    signed++;
    const ix=groups.slice().sort((a,b)=>a[0]-b[0]);
    const profile=ix.flatMap(([v,m])=>Array(m).fill(v));
    const ranges=[];
    for(const [v,m] of ix){
      const rest=profile.slice();rest.splice(rest.indexOf(v),1);
      const a=(15+v)/2,b=15-a;
      const lo=sum(rest.slice(0,2*a)), hi=a?sum(rest.slice(-2*a)):0;
      const minimum=g=>Math.ceil((2*g*(g-1)+(g%2===0?g:0))/3);
      // F is the sum of y at red neighbors. Use both colors' internal pairs.
      const redCap=2*(155+X/3-15*a-minimum(b));
      const blueCap=X-v+2*(155-X/3-15*b-minimum(a));
      let maxF=Math.min(hi,redCap,blueCap,Math.floor((60-2*v*v+X-v)/2));
      maxF-=((maxF-lo)%2+2)%2;
      if(maxF<lo)return;
      ranges.push({v,m,lo:2*lo-X+v,hi:2*maxF-X+v});
    }
    let remaining=2*B-sum(ranges.map(r=>r.m*r.lo));
    if(remaining<0||remaining%4)return;
    let T=0;
    for(const r of ranges.sort((x,y)=>Math.abs(x.v)-Math.abs(y.v))){
      let add=Math.min(remaining,r.m*(r.hi-r.lo));remaining-=add;
      T+=Math.abs(r.v)*(add+r.m*r.lo);
    }
    if(remaining||baseline-9*Math.max(T,lower)+X*X<0)return;
    kept++;absLive.add(counts.join(','));
    if(process.argv.includes('--profiles'))console.log(JSON.stringify(Object.fromEntries(
      ix.map(([v,m])=>[(15+v)/2,m]))));
    largest=Math.max(largest,values.at(-1));bound=Math.max(bound,B);
  }
  signs(0);
}
function partition(t,left,remaining){
  if(!t){counts[0]=left;examine();return;}
  const extra=4*t*(t+1);
  for(let m=0;m<=left&&m*extra<=remaining;m++){
    counts[t]=m;partition(t-1,left-m,remaining-m*extra);
  }
}
partition(7,31,465-31);
assert(kept>0);
if(!process.argv.includes('--profiles'))
  console.log({raw,candidates,signed,kept,absolute:absLive.size,largestDoubledDeviation:largest,maxB:bound});
