import assert from 'node:assert/strict';
import {performance} from 'node:perf_hooks';
import {cpus} from 'node:os';
import {writeFileSync} from 'node:fs';

function parity(x) {
  x ^= x >>> 16; x ^= x >>> 8; x ^= x >>> 4;
  return (0x6996 >>> (x & 15)) & 1;
}
// Dot with this mask counts swaps to sort the concatenated blade words.
function lowerParity(x) {
  x ^= x >>> 1; x ^= x >>> 2; x ^= x >>> 4; x ^= x >>> 8; x ^= x >>> 16;
  return x >>> 1;
}
function sign(prefix,b) { return 1-2*parity(prefix & b); }
function add(map,key,v) {map.set(key,(map.get(key)??0)+v);}
function quartics(n) {
  const out=[];
  for(let i=0;i<n;i++) for(let j=0;j<i;j++) for(let k=0;k<j;k++) for(let l=0;l<k;l++)
    out.push((1<<i)|(1<<j)|(1<<k)|(1<<l));
  return out;
}
function makeHamiltonian(a,w) {
  const mass=w.reduce((s,v)=>s+Math.abs(v),0);
  assert.ok(3360*mass**4 < Number.MAX_SAFE_INTEGER && w.every(Number.isSafeInteger));
  return {a,w,prefix:a.map(lowerParity)};
}

// Exact sparse Liouvillian baseline. Distinct first-step endpoints need no hashing.
function paths({a,w,prefix},p) {
  const out=new Map();
  for(let i=0;i<a.length;i++) if(parity(a[i]&p)) {
    const next=a[i]^p, v=4*w[i]*sign(prefix[i],p);
    for(let j=0;j<a.length;j++) if(parity(a[j]&next))
      add(out,a[j]^next,v*w[j]*sign(prefix[j],next));
  }
  let total=0;
  for(const v of out.values()) total+=v*v;
  return total;
}
// H^2 on commuting pairs; project H^3 only onto the input quartics.
function spectrum({a,w,prefix}) {
  const h2=new Map(), norm2=w.reduce((sum,v)=>sum+v*v,0);
  h2.set(0,norm2);
  for(let i=0;i<a.length;i++) for(let j=0;j<i;j++) if(!parity(a[i]&a[j]))
    add(h2,a[i]^a[j],2*sign(prefix[i],a[j])*w[i]*w[j]);
  const h3=w.map(v=>v*norm2);
  for(let i=0;i<a.length;i++) for(let j=0;j<i;j++) if(!parity(a[i]&a[j])) {
    const overlap=sign(prefix[i],a[j])*h2.get(a[i]^a[j]);
    h3[i]+=w[j]*overlap;
    h3[j]+=w[i]*overlap;
  }
  // mu4 = sum g[T] over odd intersections with P.
  const g=new Map();
  for(const [t,b] of h2) if(t && b) g.set(t,-12*b*b);
  for(let i=0;i<a.length;i++) add(g,a[i],16*w[i]*h3[i]);
  return g;
}
function scan(g,p) {
  let total=0;
  for(const [t,v] of g) if(parity(t&p)) total+=v;
  return total;
}
function packedScan(g) {
  const keys=Int32Array.from(g.keys()), values=Float64Array.from(g.values());
  return p=>{
    let result=0;
    for(let i=0;i<keys.length;i++) result+=parity(p&keys[i])*values[i];
    return result;
  };
}
function eachSmallSubset(x,visit) {
  // Four nested set-bit walks visit each 1..4 subset once, without testing all 2^k.
  for(let a=x;a;a&=a-1) {
    const i=a & -a; visit(i,1);
    for(let b=a-i;b;b&=b-1) {
      const j=b & -b, pair=i|j; visit(pair,-2);
      for(let c=b-j;c;c&=c-1) {
        const k=c & -c, triple=pair|k; visit(triple,4);
        for(let d=c-k;d;d&=d-1) visit(triple|(d & -d),-8);
      }
    }
  }
}
function marginal(g) {
  const map=new Map();
  for(const [t,v] of g) eachSmallSubset(t,(s,factor)=>add(map,s,v*factor));
  return p=>{
    let value=0;
    for(let s=p;s;s=(s-1)&p) value+=map.get(s)??0;
    return value;
  };
}
// Increasing bit positions i1 < ... < ij have colex rank sum C(ik,k).
function mutableMarginal(n) {
  const binom=Array.from({length:5},()=>new Int32Array(n+1));
  binom[0].fill(1);
  for(let k=1;k<=4;k++) for(let i=1;i<=n;i++)
    binom[k][i]=binom[k][i-1]+binom[k-1][i-1];
  const [one,two,three,four]=[1,2,3,4].map(k=>new Float64Array(binom[k][n]));
  function walk(t,visit1,visit2,visit3,visit4) {
    for(let a=t;a;a&=a-1) {
      const i=31-Math.clz32(a & -a);
      visit1(i);
      for(let b=a&(a-1);b;b&=b-1) {
        const j=i+binom[2][31-Math.clz32(b & -b)]; visit2(j);
        for(let c=b&(b-1);c;c&=c-1) {
          const k=j+binom[3][31-Math.clz32(c & -c)]; visit3(k);
          for(let d=c&(c-1);d;d&=d-1) visit4(k+binom[4][31-Math.clz32(d & -d)]);
        }
      }
    }
  }
  let weight;
  const update=[i=>{one[i]+=weight;},i=>{two[i]-=2*weight;},
    i=>{three[i]+=4*weight;},i=>{four[i]-=8*weight;}];
  let total;
  const read=[i=>{total+=one[i];},i=>{total+=two[i];},
    i=>{total+=three[i];},i=>{total+=four[i];}];
  return {
    add(t,v) {weight=v; walk(t,...update);},
    query(p) {total=0; walk(p,...read); return total;}
  };
}
function compactMarginal(g,n) {
  const table=mutableMarginal(n);
  for(const [t,v] of g) table.add(t,v);
  return table.query;
}
function walsh(g,n) {
  // All spectral masks have even grade, so their last bit follows from the others.
  const width=2**(n-1), low=width-1, v=new Float64Array(width);
  for(const [t,weight] of g) v[t&low]=weight;
  for(let h=1;h<v.length;h*=2) for(let start=0;start<v.length;start+=2*h)
    for(let j=start;j<start+h;j++) {
      const a=v[j], b=v[j+h]; v[j]=a+b; v[j+h]=a-b;
    }
  return p=>(v[0]-v[(p&low)^((p&width)?low:0)])/2;
}
function random(seed) {
  let x=seed;
  return ()=>{x^=x<<13; x^=x>>>17; x^=x<<5; return x>>>0;};
}
function shuffled(x,next) {
  x=x.slice();
  for(let i=x.length-1;i>0;i--) {const j=next()%(i+1); [x[i],x[j]]=[x[j],x[i]];}
  return x;
}

// Independent Jordan-Wigner oracle builds dense Gaussian-integer matrices columnwise.
// Evaluate H^2 P - 2 H P H + P H^2 directly using matrix commutators.
function jw(mask,n) {
  const dim=2**(n/2), out=new Float64Array(2*dim*dim);
  for(let col=0;col<dim;col++) {
    let row=col, phase=0;
    for(let g=n-1;g>=0;g--) if(mask & (1<<g)) {
      const bit=g>>>1;
      for(let b=0;b<bit;b++) phase+=2*((row>>>b)&1);
      if(g&1) phase+=1+2*((row>>>bit)&1);
      row^=1<<bit;
    }
    out[2*(row*dim+col)+(phase&1)]=(phase&2) ? -1 : 1;
  }
  return out;
}
function comm(a,b,dim) {
  const c=new Float64Array(a.length);
  for(let i=0;i<dim;i++) for(let j=0;j<dim;j++) for(let k=0;k<dim;k++) {
    const ij=2*(i*dim+j), ik=2*(i*dim+k), kj=2*(k*dim+j);
    c[ij]+=a[ik]*b[kj]-a[ik+1]*b[kj+1]-b[ik]*a[kj]+b[ik+1]*a[kj+1];
    c[ij+1]+=a[ik]*b[kj+1]+a[ik+1]*b[kj]-b[ik]*a[kj+1]-b[ik+1]*a[kj];
  }
  return c;
}
function matrixOracle(h,n) {
  const dim=2**(n/2), H=new Float64Array(2*dim*dim);
  for(let i=0;i<h.a.length;i++) {
    const term=jw(h.a[i],n);
    for(let j=0;j<H.length;j++) H[j]+=h.w[i]*term[j];
  }
  return p=>{
    const twice=comm(H,comm(H,jw(p,n),dim),dim);
    return twice.reduce((v,x)=>v+x*x,0)/dim;
  };
}
// Apply 2^3 joint spectral projectors to a dense basis to certify multiplicities.
function jointEnergies(a,p) {
  const gamma=a.map(mask=>jw(mask,8)), probe=jw(p,8), dim=16;
  for(const g of gamma) {
    const bracket=comm(g,probe,dim);
    assert.equal(bracket.reduce((s,v)=>s+v*v,0)/dim,4);
  }
  const spectra=[{},{}];
  // For each nonvanishing joint eigenspace, tr product(I+s_i Gamma_i)/16 is its rank.
  for(let choice=0;choice<16;choice++) {
    const eigen=a.map((_,i)=>1-2*((choice>>>i)&1));
    let trace=0;
    for(let col=0;col<dim;col++) {
      let v=new Float64Array(2*dim); v[2*col]=1;
      for(let i=0;i<gamma.length;i++) {
        const g=gamma[i], next=v.slice();
        for(let r=0;r<dim;r++) for(let k=0;k<dim;k++) {
          const pos=2*(r*dim+k), s=eigen[i];
          next[2*r]+=s*(g[pos]*v[2*k]-g[pos+1]*v[2*k+1]);
          next[2*r+1]+=s*(g[pos]*v[2*k+1]+g[pos+1]*v[2*k]);
        }
        v=next;
      }
      trace+=v[2*col];
    }
    if(!trace) continue;
    for(let i=0;i<2;i++) {
      const energy=eigen[0]+eigen[1]+eigen[2]+(1-2*i)*eigen[3];
      spectra[i][energy]=(spectra[i][energy]??0)+trace/16;
    }
  }
  assert.deepEqual(spectra,[{'-4':2,0:12,4:2},{'-2':8,2:8}]);
  return spectra;
}
function certificate() {
  const all=quartics(8);
  let checks=0;
  for(const seed of [11,97,1009]) {
    const next=random(seed), a=shuffled(all,next).slice(0,35);
    const h=makeHamiltonian(a,a.map(()=>next()%7-3));
    const matrix=matrixOracle(h,8), g=spectrum(h), index=marginal(g), full=walsh(g,8);
    const compact=compactMarginal(g,8), packed=packedScan(g);
    for(const p of all) {
      const expected=matrix(p);
      for(const v of [paths(h,p),index(p),scan(g,p),full(p),compact(p),packed(p)]) assert.equal(v,expected);
      checks++;
    }
  }
  const a=[15,51,204,240], p=77; // 0123, 0145, 2367, 4567; probe 0236.
  const witness=[];
  for(const last of [1,-1]) {
    const h=makeHamiltonian(a,[1,1,1,last]);
    const value=matrixOracle(h,8)(p);
    assert.equal(paths(h,p),value); assert.equal(marginal(spectrum(h))(p),value);
    witness.push(value);
  }
  assert.notEqual(...witness);
  // A degree <=3 polynomial on probe membership has zero fourth mixed difference.
  // No transversal here coincides with either Hamiltonian term.
  const disjoint=makeHamiltonian([15,240],[1,1]), axes=[[0,8],[1,9],[4,10],[5,11]];
  let difference=0;
  for(let choice=0;choice<16;choice++) {
    const p=axes.reduce((s,axis,i)=>s|(1<<axis[(choice>>>i)&1]),0);
    difference+=sign(15,choice)*paths(disjoint,p);
  }
  assert.equal(difference,384);
  return {matrixQueries:checks,witness:{supports:a,probe:p,fourth:witness,energies:jointEnergies(a,p)},fourthDifference:difference};
}
export {parity,sign,quartics,makeHamiltonian,paths,spectrum,packedScan,mutableMarginal,walsh,random,shuffled,matrixOracle};
if(import.meta.main) run();
function run() {
const verified=certificate();
if(process.argv.includes('--verify')) { console.log(JSON.stringify(verified,null,2)); process.exit(0); }
const rows=[];
for(const [n,m,batch,model='random'] of [[12,60,256],[16,220,256],[26,220,512],[30,600,384],[30,600,4096],[30,30,384,'ring']]) {
  const seed=419+n, next=random(seed), universe=quartics(n);
  const a=model==='ring' ? Array.from({length:n},(_,i)=>
    [0,1,2,3].reduce((s,j)=>s|(1<<((i+j)%n)),0)) : shuffled(universe,next).slice(0,m);
  const weights=a.map(()=>next()%2 ? 1 : -1);
  const h=makeHamiltonian(a,weights), probes=shuffled(universe,next).slice(0,batch);
  const large=batch>1000;
  const oracle=large ? packedScan(spectrum(h)) : p=>paths(h,p);
  const reference=probes.map(oracle);
  if(large) for(let j=0;j<batch;j+=32) assert.equal(reference[j],paths(h,probes[j]));
  const methods={paths:()=>p=>paths(h,p), spectrumScan:()=>packedScan(spectrum(h)),
    index:()=>marginal(spectrum(h)),compact:()=>compactMarginal(spectrum(h),n)};
  if(n<=16) methods.walsh=()=>walsh(spectrum(h),n);
  if(large) delete methods.paths;
  const names=Object.keys(methods), timings={};
  for(const k of names) timings[k]=[];
  for(let round=-1;round<5;round++) for(let offset=0;offset<names.length;offset++) {
    const k=names[(offset+round+names.length)%names.length];
    const t0=performance.now(), fn=methods[k](), t1=performance.now();
    const values=probes.map(fn), t2=performance.now();
    assert.deepEqual(values,reference);
    if(round>=0) timings[k].push({build:t1-t0,queries:t2-t1,total:t2-t0});
  }
  const median=v=>v.toSorted((a,b)=>a-b)[2];
  const medians=Object.fromEntries(names.map(k=>[k,Object.fromEntries(
    ['build','queries','total'].map(field=>[field,median(timings[k].map(t=>t[field]))]))]));
  rows.push({n,m,batch,model,seed,medians,timings,spectrumKeys:spectrum(h).size});
  console.log(n,m,JSON.stringify(medians));
}
writeFileSync(new URL('fourth-results.json',import.meta.url),JSON.stringify({
  node:process.version,cpu:cpus()[0].model,verified,rows
},null,2)+'\n');
console.log(verified);
}
