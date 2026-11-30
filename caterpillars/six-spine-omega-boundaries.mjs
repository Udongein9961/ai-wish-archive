import assert from 'node:assert/strict';

const size=12;
const zero=[0n,0n],one=[1n,0n],omega=[0n,1n],alpha=[1n,-1n];
const phases=[one,[1n,1n],omega,[-1n,0n],[-1n,-1n],[0n,-1n]];
const add=([a,b],[c,d])=>[a+c,b+d];
const multiply=([a,b],[c,d])=>[a*c-b*d,a*d+b*c-b*d];
const scale=(n,[a,b])=>[n*a,n*b];
const constant=a=>[a,...Array(size-1).fill(zero)];
const plus=(a,b)=>a.map((x,i)=>add(x,b[i]));
function times(a,b) {
  const out=constant(zero);
  for(let i=0;i<size;i++)for(let j=0;i+j<size;j++){
    out[i+j]=add(out[i+j],multiply(a[i],b[j]));
  }
  return out;
}
function inverse(a) {
  assert.deepEqual(a[0],one);
  const out=constant(one);
  for(let i=1;i<size;i++)for(let j=1;j<=i;j++){
    out[i]=add(out[i],scale(-1n,multiply(a[j],out[i-j])));
  }
  return out;
}
const q=[omega,alpha,...Array(size-2).fill(zero)];
const qPowers=[constant(one)];
for(let i=1;i<=30;i++)qPowers.push(times(qPowers.at(-1),q));
const local=Array.from({length:4},(_,i)=>qPowers.slice(0,4).filter((_,j)=>i!==j).reduce(plus));
function divideAlpha(a) {
  return a.map(v=>multiply(v,[2n,1n]).map(n=>{
    assert.equal(n%3n,0n);
    return n/3n;
  }));
}
const invG=inverse(divideAlpha(local[1]));
const F=times(divideAlpha(local[3]),invG);
const R=times(divideAlpha(local[2]),invG);
const reduced=R.map(v=>multiply(v,phases[5]));
assert.deepEqual(reduced.slice(0,2),[one,zero]);
reduced[0]=zero;
const reducedPowers=[constant(one)];
for(let i=1;i<=5;i++)reducedPowers.push(times(reducedPowers.at(-1),reduced));
const FPowers=[constant(one)];
for(let i=1;i<size;i++)FPowers.push(times(FPowers.at(-1),F));

const wordShapes=Array.from({length:6}).reduce(current=>current.flatMap(word=>[0,1,2,3]
  .flatMap(c=>c!==word.at(-1)?[[...word,c]]:[])),[[]]).map(word=>({
  word,weight:word.reduce((a,b)=>a+b),
  zeros:word.flatMap((c,i)=>c===0?[i]:[]),
  exceptional:word.flatMap((c,i)=>c===0||c===3?[i]:[]),
  twos:word.flatMap((c,i)=>c===2?[i]:[]),
})).filter(t=>t.exceptional.length!==0);
const sumAt=(e,sites)=>sites.reduce((n,i)=>n+e[i],0);
const phaseAt=n=>phases[Number((n%6n+6n)%6n)];
const weights=new Map();
function basis(w,e) {
  const key=[w,e].join();
  if(!weights.has(key)) {
    weights.set(key,reducedPowers.map(f=>times(times(qPowers[w],FPowers[e]),f)));
  }
  return weights.get(key);
}
const binomial=(n,k)=>{
  let value=1n;
  for(let j=1n;j<=BigInt(k);j++)value=value*(n-j+1n)/j;
  return value;
};
const stencils=new Map();

export function leadingExceptionalWeight(leaves,exponent) {
  let value=zero;
  for(const [i,n] of leaves.entries()) {
    if(n!==exponent)continue;
    for(const first of (i===0?[1]:[1,2]))for(const second of (i===5?[1]:[1,2])){
      let phase=0;
      for(let j=0;j<leaves.length;j++) {
        if(i===j)continue;
        const color=j<i?1+(first+j-1)%2:1+(second+j-i-2)%2;
        phase+=2*color+(color===2?leaves[j]:0);
      }
      value=add(value,phases[phase%6]);
    }
  }
  return value;
}

// After the low exceptional positions are fixed, phases of all leaf exponents
// remain fixed modulo six. Provided the least exponent is three, the exceptional
// contribution has degree at most one in the leaf exponents through order six.
export function omegaBoundaryJet(representatives,free,leaves,order,includePure=true) {
  assert(Number.isInteger(order)&&6<=order&&order<12);
  assert(representatives.every((n,i)=>n>=3&&(!free[i]||n>order)));
  const key=[order,...representatives.map((n,i)=>free[i]?12+n%6:n>order?12+n%6:n)].join();
  if(!stencils.has(key)){
    const entries=[];
    for(const row of wordShapes){
      const e=sumAt(representatives,row.exceptional);
      if(e>order)continue;
      const S=row.weight+sumAt(representatives,row.zeros);
      const phase=phaseAt(BigInt(sumAt(representatives,row.twos)));
      entries.push({sites:row.twos,data:basis(S,e).slice(0,1+Math.floor((order-e)/2))
        .map(s=>s.slice(0,order+1).map(a=>multiply(a,phase)))});
    }
    stencils.set(key,entries);
  }
  const out=Array(order+1).fill(zero);
  for(const {sites,data} of stencils.get(key)){
    const L=sites.reduce((n,i)=>n+leaves[i],0n);
    for(const [k,s] of data.entries()){
      const coefficient=binomial(L,k);
      for(let j=0;j<=order;j++)out[j]=add(out[j],scale(coefficient,s[j]));
    }
  }
  for(const sites of (includePure?[[0,2,4],[1,3,5]]:[])){
    const L=sites.reduce((n,i)=>n+leaves[i],0n),phase=phaseAt(L);
    for(let k=0;k<=Math.floor(order/2);k++){
      const coefficient=scale(binomial(L,k),phase),s=basis(9,0)[k];
      for(let j=0;j<=order;j++)out[j]=add(out[j],multiply(coefficient,s[j]));
    }
  }
  return out;
}
