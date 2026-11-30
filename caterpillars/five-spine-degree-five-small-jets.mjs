import assert from 'node:assert/strict';
const precision=5;
const zero=[0n,0n], one=[1n,0n], omega=[0n,1n], alpha=[1n,-1n];
const phases=[[1n,0n],[1n,1n],[0n,1n],[-1n,0n],[-1n,-1n],[0n,-1n]];
const add=([a,b],[c,d])=>[a+c,b+d];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c-b*d];
const scale=([a,b],k)=>[k*a,k*b];
const constant=value=>[value,...Array(precision-1).fill(zero)];
const plus=(a,b)=>a.map((x,i)=>add(x,b[i]));
function times(a,b){
  const out=constant(zero);
  for(let i=0;i<precision;i++)for(let j=0;i+j<precision;j++)out[i+j]=add(out[i+j],mul(a[i],b[j]));
  return out;
}
function pow(a,n){let out=constant(one);for(let i=0;i<n;i++)out=times(out,a);return out;}
function inverse(a){
  assert.deepEqual(a[0],one);
  const out=constant(one);
  for(let i=1;i<precision;i++)for(let j=1;j<=i;j++)out[i]=add(out[i],scale(mul(a[j],out[i-j]),-1n));
  return out;
}
const q=[omega,alpha,...Array(precision-2).fill(zero)];
const colors=[0,1,2,3], powers=colors.map(c=>pow(q,c));
const load=colors.map(c=>powers.filter((_,i)=>i!==c).reduce(plus));
const div=poly=>poly.map(x=>mul(x,[2n,1n]).map(n=>{assert.equal(n%3n,0n);return n/3n;}));
const inv=inverse(div(load[1]));
const factors=load.map(poly=>times(div(poly),inv));
const normalized=factors[2].map(x=>mul(x,phases[5]));
const r=[[0n,0n],...normalized.slice(1)];
assert.deepEqual(r[1],zero);
assert.deepEqual(r[2],scale(alpha,2n));
const r2=times(r,r);
const fixed=Array.from({length:5},(_,e)=>colors.map(c=>times(powers[c],pow(factors[c],e))));
const fn=(phase,e,c)=>{
  if(phase<5)return fixed[phase][c];
  if(c===0||c===3)return constant(zero);
  if(c===1)return q;
  const expansion=plus(constant(one),plus(r.map(x=>scale(x,e)),r2.map(x=>scale(x,e*(e-1n)/2n))));
  return times(powers[2],expansion).map(x=>mul(x,phases[phase%6]));
};
function normalizedOmegaJet(representative,leaves){
 let state;
 for(const [i,e] of leaves.entries()){
   const previous=state;
   state=colors.map(c=>{
     const local=fn(representative[i],e,c);
     return previous?times(local,previous.filter((_,j)=>c!==j).reduce(plus)):local;
   });
 }
 return state.reduce(plus);
}

export function normalizedOmegaFourth(representative,leaves) {
  return normalizedOmegaJet(representative,leaves)[4];
}

export function checkNormalizedOmegaJet(leaves, specialization) {
  const total=leaves.reduce((a,b)=>a+b,0);
  const normalized=normalizedOmegaJet(leaves,leaves.map(BigInt));
  const direct=specialization.reduceRight((series,coefficient)=>
    plus(times(series,q),constant([coefficient,0n])),constant(zero));
  assert.deepEqual(times(normalized,pow(load[1],total)),direct);
}
