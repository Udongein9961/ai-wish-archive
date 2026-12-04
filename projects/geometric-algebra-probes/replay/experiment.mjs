import assert from 'node:assert/strict';
import os from 'node:os';
import { performance } from 'node:perf_hooks';
import { writeFileSync } from 'node:fs';

// Euclidean, unit-normalized Majoranas. Masks use at most 30 bits.
function pop(x) {
  x -= (x >>> 1) & 0x55555555;
  x = (x & 0x33333333) + ((x >>> 2) & 0x33333333);
  return (((x + (x >>> 4)) & 0x0f0f0f0f) * 0x01010101) >>> 24;
}
function parity(x) {
  x ^= x >>> 16;
  x ^= x >>> 8;
  x ^= x >>> 4;
  return (0x6996 >>> (x & 15)) & 1;
}
function pair({a,w}) {
  let total = 0;
  for (let i = 0; i < a.length; i++)
    for (let j = 0; j < i; j++)
      total += parity(a[i] & a[j]) * w[i] * w[j];
  return total;
}
// Bit-sliced parity over 32 terms in parallel. Weight magnitude bit planes.
function sliced({a,w,n}) {
  const blocks = Math.ceil(a.length / 32);
  const coords = Array.from({length:n}, () => new Int32Array(blocks));
  const bits = 32 - Math.clz32(w.reduce((m,v) => Math.max(m,v),0));
  const planes = Array.from({length:bits}, () => new Int32Array(blocks));
  for (let j = 0; j < a.length; j++) {
    const b = j >>> 5, flag = 1 << (j & 31);
    for (let x = a[j]; x; x &= x-1) coords[31-Math.clz32(x & -x)][b] |= flag;
    for (let h = 0; h < bits; h++) if ((w[j] >>> h) & 1) planes[h][b] |= flag;
  }
  const hits = new Int32Array(blocks);
  let total = 0;
  for (let i = 0; i < a.length; i++) {
    const last = i >>> 5;
    hits.fill(0,0,last+1);
    for (let x = a[i]; x; x &= x-1) {
      const row = coords[31-Math.clz32(x & -x)];
      for (let b = 0; b <= last; b++) hits[b] ^= row[b];
    }
    hits[last] &= (1 << (i & 31))-1;
    let sum = 0;
    for (let h = 0; h < bits; h++) {
      const plane = planes[h];
      let count = 0;
      for (let b = 0; b <= last; b++) count += pop(hits[b] & plane[b]);
      sum += count * 2**h;
    }
    total += w[i]*sum;
  }
  return total;
}
function walsh({a,w,n}) {
  const table = new Float64Array(2**n);
  let mass = 0;
  for (let i=0;i<a.length;i++) { table[a[i]] += w[i]; mass += w[i]; }
  for (let h=1;h<table.length;h*=2) {
    for (let start=0;start<table.length;start+=2*h) for (let j=start;j<start+h;j++) {
      const l=table[j], r=table[j+h];
      table[j]=l+r;
      table[j+h]=l-r;
    }
  }
  let total=0;
  for (let i=0;i<a.length;i++) total += w[i]*(mass-table[a[i]]);
  return total/4;
}
function center({a,n}) {
  let c=0, nearest=Infinity, toggle=0;
  for (let b=0;b<n;b++) {
    let count=0;
    for (const x of a) count += (x >>> b) & 1;
    const delta=2*count-a.length;
    if (delta>0) c |= 1<<b;
    if (Math.abs(delta)<nearest) { nearest=Math.abs(delta); toggle=1<<b; }
  }
  return parity(c) ? c^toggle : c;
}
function moments(data,c=0) {
  const {a,w}=data;
  const sums=new Map();
  const signMass=[0,0];
  let total=0;
  for (let i=0;i<a.length;i++) {
    const x=a[i]^c, color=parity(x & c), signed=color ? -w[i] : w[i];
    total += w[i]*signMass[1-color];
    signMass[color] += w[i];
    for (let sub=x;sub;sub=(sub-1)&x) {
      const old=sums.get(sub) ?? 0;
      total += signed*old*(-2)**(pop(sub)-1);
      sums.set(sub,old+signed);
    }
  }
  return total;
}
// For uniform grade 4, unique supports, distinct terms overlap in at most 3 sites.
// Colexicographic ranks encode pairs and triples without a hash table.
function quarticIndex(n) {
  const one=new Float64Array(n), two=new Float64Array(n*(n-1)/2);
  const three=new Float64Array(n*(n-1)*(n-2)/6);
  const site=new Int32Array(4);
  return function update(x, change, oldWeight) {
    let delta=-8*oldWeight;
    for (let j=0;j<4;j++) {
      const b=31-Math.clz32(x & -x);
      site[j]=b;
      x &= x-1;
      delta+=one[b]; one[b]+=change;
      for (let k=0;k<j;k++) {
        const m=site[k], key=b*(b-1)/2+m;
        delta-=2*two[key]; two[key]+=change;
        for (let l=0;l<k;l++) {
          const triple=b*(b-1)*(b-2)/6+m*(m-1)/2+site[l];
          delta+=4*three[triple]; three[triple]+=change;
        }
      }
    }
    return change*delta;
  };
}
function quartic({a,w,n}) {
  const update=quarticIndex(n);
  let total=0;
  for(let i=0;i<a.length;i++) total+=update(a[i],w[i],0);
  return total;
}
function centeredQuartic(data) {
  const c=center(data), update=quarticIndex(data.n);
  const mass=[0,0];
  let total=0;
  for(let i=0;i<data.a.length;i++) {
    const x=data.a[i]^c, color=parity(x & c), weight=data.w[i];
    if(pop(x)!==4) throw Error('residual grade must equal four');
    total+=weight*mass[1-color]+update(x,color ? -weight : weight,0);
    mass[color]+=weight;
  }
  return total;
}
// Batch contraction of rank-1/2/3 subset incidence vectors. Independent static baseline.
function batchQuartic({a,w,n}) {
  const singles=new Float64Array(n);
  const pairs=new Float64Array(n*(n-1)/2);
  const triples=new Float64Array(n*(n-1)*(n-2)/6);
  let self=0;
  for(let i=0;i<a.length;i++) {
    self+=w[i]**2;
    for(let x=a[i];x;x&=x-1) {
      const b=31-Math.clz32(x & -x);
      singles[b]+=w[i];
      const below=a[i]&((1<<b)-1);
      for(let y=below;y;y&=y-1) {
        const c=31-Math.clz32(y & -y);
        pairs[b*(b-1)/2+c]+=w[i];
        for(let z=below&((1<<c)-1);z;z&=z-1) {
          const d=31-Math.clz32(z & -z);
          triples[b*(b-1)*(b-2)/6+c*(c-1)/2+d]+=w[i];
        }
      }
    }
  }
  const norm=row=>row.reduce((sum,x)=>sum+x*x,0);
  return (norm(singles)-2*norm(pairs)+4*norm(triples)-8*self)/2;
}
function rng(seed) {
  let x=seed;
  return () => { x^=x<<13; x^=x>>>17; x^=x<<5; return x>>>0; };
}
function sample(n,m,grade,shift,seed) {
  const next=rng(seed), terms=new Map();
  while (terms.size<m) {
    let x=0;
    while(pop(x)<grade) x |= 1<<(next()%n);
    terms.set(x^shift,1+next()%7);
  }
  return {n,a:Int32Array.from(terms.keys()),w:Int32Array.from(terms.values())};
}
function equal(actual,expected) { assert.equal(actual,expected); }
// Independent sign oracle: count swaps to sort the concatenated generator words.
function sign(a,b) {
  let swaps=0;
  for(let i=0;i<8;i++) for(let j=0;j<i;j++) swaps+=((a>>>i)&1)*((b>>>j)&1);
  return swaps%2;
}
function verify() {
  const even=Array.from({length:256},(_,i)=>i).filter(x=>!parity(x));
  for(const a of even) for(const b of even) equal(sign(a,b)^sign(b,a),parity(a&b));
  const data={n:8,a:even,w:even.map((_,i)=>1+i%7)};
  const ref=pair(data);
  for(const c of even) equal(moments(data,c),ref);
  equal(walsh(data),ref); equal(sliced(data),ref);
  for(let seed=1;seed<=30;seed++) {
    const d=sample(12,83,4,0,seed);
    equal(quartic(d),pair(d));
    equal(sliced(d),pair(d));
  }
  // All quartics with equal weights. Fixed term has 4*C(n-4,3)+4*(n-4) odd overlaps.
  const n=18, choose3=t=>t*(t-1)*(t-2)/6;
  const a=[];
  for(let x=0;x<2**n;x++) if(pop(x)===4) a.push(x);
  const full={n,a,w:a.map(()=>1)};
  equal(quartic(full),a.length*(4*choose3(n-4)+4*(n-4))/2);
  // Two quartic families with the same first and second marginals; one fixed probe.
  const families=[[],[]], probe=1+4+16+128;
  for(let z=0;z<8;z++) {
    const support=64+(1<<(z&1))+(4<<((z>>>1)&1))+(16<<((z>>>2)&1));
    families[parity(z)].push(support);
  }
  const inputs=families.map(f=>({a:[...f,probe],n:8,w:Array(5).fill(1)}));
  for(let sub=1;sub<256;sub++) if(pop(sub)<=2) {
    const counts=inputs.map(d=>d.a.filter(x=>(x&sub)===sub).length);
    equal(counts[0],counts[1]);
  }
  assert.deepEqual(inputs.map(pair),[4,0]);
}
verify();
// Open, spinful Hubbard chain in centered density convention, energy units x4.
function hubbard(sites) {
  const a=[],w=[];
  for(let j=0;j<sites;j++) {
    a.push(15<<(4*j)); w.push(5); // U=5
    if(j+1===sites) continue;
    for(const spin of [0,1]) {
      const q=4*j+2*spin;
      a.push((1<<q)|(1<<(q+5)),(1<<(q+1))|(1<<(q+4)));
      w.push(2,2); // t=1
    }
  }
  return {n:4*sites,a:Int32Array.from(a),w:Int32Array.from(w)};
}
const rows=[];
for (const [name,n,m,k,shift] of [
  ['tiny',30,20,4,0],['quartic-small',30,500,4,0],['quartic',30,6000,4,0],
  ['quartic-large',30,20000,4,0],['translated',30,6000,4,0x3fff],
  ['high-grade',20,3000,10,0],['high-grade-small',30,120,14,0],
  ['Hubbard-7',28,31,null,0]
]) {
  const d=k===null ? hubbard(7) : sample(n,m,k,shift,17099);
  const methods={pair,sliced};
  if(n<=20) methods.walsh=walsh;
  // Bound all intermediate absolute integer contributions by W^2 * 3^radius.
  const mass=d.w.reduce((s,v)=>s+v,0);
  const feasible=c=>{
    const radius=d.a.reduce((r,x)=>Math.max(r,pop(x^c)),0);
    return mass**2*3**radius < Number.MAX_SAFE_INTEGER &&
      d.a.reduce((s,x)=>s+2**pop(x^c),0)<8e6;
  };
  if(feasible(0)) methods.moments=d=>moments(d);
  if(feasible(center(d))) methods.centered=d=>moments(d,center(d));
  if(k===4 && shift===0) { methods.quartic=quartic; methods.batch=batchQuartic; }
  if(shift) methods.centeredQuartic=centeredQuartic;
  const expected=pair(d), samples={};
  const entries=Object.entries(methods);
  for(const [key,fn] of entries) { equal(fn(d),expected); samples[key]=[]; }
  for(let r=0;r<5;r++) for(let j=0;j<entries.length;j++) {
    const [key,fn]=entries[(r+j)%entries.length];
    const start=performance.now(), result=fn(d), elapsed=performance.now()-start;
    equal(result,expected); samples[key].push(elapsed);
  }
  rows.push({name,n,m,k,shift,seed:17099,weightedPairs:expected,samples});
  console.log(name,expected,Object.fromEntries(Object.entries(samples).map(([k,v])=>[k,+v.toSorted((a,b)=>a-b)[2].toFixed(3)])));
}
function updateTrial(seed) {
  const d=sample(30,6000,4,0,seed);
  const next=rng(seed+1);
  const edits=Array.from({length:3000},()=>[next()%d.a.length,next()%8]);
  const timings={};
  let reference;
  for(const method of ['scan','neighbors','index']) {
    const w=d.w.slice(), start=performance.now();
    let total=0, update, neighbors;
    if(method==='index') {
      update=quarticIndex(d.n);
      for(let i=0;i<w.length;i++) total+=update(d.a[i],w[i],0);
    } else if(method==='neighbors') {
      neighbors=Array.from({length:w.length},()=>[]);
      for(let i=0;i<w.length;i++) for(let j=0;j<i;j++) if(parity(d.a[i]&d.a[j])) {
        neighbors[i].push(j); neighbors[j].push(i); total+=w[i]*w[j];
      }
    } else total=pair(d);
    const ready=performance.now(), trace=[];
    for(const [i,newWeight] of edits) {
      const change=newWeight-w[i];
      if(method==='scan') {
        let degree=0;
        for(let j=0;j<w.length;j++) degree+=w[j]*parity(d.a[i]&d.a[j]);
        total+=change*degree;
      } else if(method==='neighbors') {
        let degree=0;
        for(const j of neighbors[i]) degree+=w[j];
        total+=change*degree;
      } else total+=update(d.a[i],change,w[i]);
      w[i]=newWeight;
      trace.push(total);
    }
    const end=performance.now();
    equal(total,pair({...d,w}));
    if(reference) assert.deepEqual(trace,reference); else reference=trace;
    timings[method]={buildMs:ready-start,editsMs:end-ready,final:total};
  }
  return {seed,timings};
}
const updates=[311,312,313,314,315].map(updateTrial);
writeFileSync(new URL('results.json',import.meta.url),JSON.stringify({
  node:process.version,platform:process.platform,cpu:os.cpus()[0].model,rows,updates
},null,2)+'\n');
