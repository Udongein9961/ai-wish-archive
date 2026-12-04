import assert from 'node:assert/strict';
import {cpus} from 'node:os';
import {performance} from 'node:perf_hooks';
import {writeFileSync} from 'node:fs';
import {random} from './fourth.mjs';

// Input to the kernels is the probe cut: rows are flipped sites, columns are
// the other sites. The target has been permuted to (0,0). The Fourier variable
// is x=2t. Integer weights and integer-valued local fields are assumed here.
const blind=Infinity;
function increment(map,key,amount) {
  const next=(map.get(key)??0)+amount;
  if(next) map.set(key,next); else map.delete(key);
}
function twoSites(rows) {
  const [a,b]=rows;
  if(!a[0] || !b[0]) return blind;
  const counts=new Map();
  for(let j=1;j<a.length;j++) {
    increment(counts,Math.abs(a[j]+b[j]),1);
    increment(counts,Math.abs(a[j]-b[j]),-1);
  }
  if(!counts.size) return blind;
  const entries=Array.from(counts,([f,c])=>({square:BigInt(f)**2n,weighted:BigInt(c)}));
  // Moment zero already matches. A Vandermonde system bounds the search.
  for(let r=1;r<entries.length;r++) {
    let sum=0n;
    for(const e of entries) { e.weighted*=e.square; sum+=e.weighted; }
    if(sum) return 2+2*r;
  }
  throw Error('nonzero multiplicities with zero Vandermonde transform');
}
function signatures(rows) {
  assert.ok(rows.length>=1 && rows.length<=24);
  const terms=new Map();
  function add(f,sign) {
    const key=f.toSorted((a,b)=>a-b).join(',');
    increment(terms,key,sign);
  }
  for(let z=0;z<2**(rows.length-1);z++) {
    const f=rows[0].slice();
    for(let i=1;i<rows.length;i++) {
      const s=(z&(1<<(i-1))) ? -1 : 1;
      for(let j=0;j<f.length;j++) f[j]+=s*rows[i][j];
    }
    add(f.map(Math.abs),1);
    f[0]-=2*rows[0][0];
    add(f.map(Math.abs),-1);
  }
  return Array.from(terms,([key,c])=>({fields:key.split(',').map(Number),c:BigInt(c)}));
}
function pascal(n) {
  const triangle=[[1n]];
  for(let i=1;i<=n;i++) {
    const prev=triangle.at(-1), row=[1n];
    for(let j=1;j<i;j++) row.push(prev[j-1]+prev[j]);
    row.push(1n); triangle.push(row);
  }
  return triangle;
}
// Independent Rademacher sums: even moments of X+f*s via the binomial theorem.
function lowOrder(terms,k) {
  const choose=pascal(2*k), diff=Array(k+1).fill(0n);
  for(const {fields,c} of terms) {
    const moments=[1n,...Array(k).fill(0n)];
    for(const f of fields) if(f) {
      const powers=[1n], square=BigInt(f)**2n;
      for(let j=1;j<=k;j++) powers.push(powers[j-1]*square);
      for(let r=k;r>0;r--) for(let j=1;j<=r;j++)
        moments[r]+=choose[2*r][2*j]*powers[j]*moments[r-j];
    }
    for(let r=1;r<=k;r++) diff[r]+=c*moments[r];
  }
  for(let r=1;r<=k;r++) if(diff[r]) return 2*r;
  return blind; // No difference through 2k; caller certifies higher orders.
}
function orderFromHistogram(h,offset) {
  const entries=[];
  for(let i=offset;i<h.length;i++) {
    const d=h[i]+(i===offset ? 0n : h[2*offset-i]);
    if(d) entries.push({square:BigInt(i-offset)**2n,value:d});
  }
  if(!entries.length) return blind;
  for(let r=1;r<entries.length;r++) {
    let sum=0n;
    for(const e of entries) {e.value*=e.square; sum+=e.value;}
    if(sum) return 2*r;
  }
  throw Error('invalid signed histogram');
}
function histogramOrder(terms) {
  if(!terms.length) return blind;
  const mass=terms.reduce((m,{fields})=>Math.max(m,fields.reduce((s,v)=>s+v,0)),0);
  const h=Array(2*mass+1).fill(0n);
  for(const {fields,c} of terms) {
    let poly=[c], span=0;
    for(const f of fields) {
      const next=Array(poly.length+2*f).fill(0n);
      for(let i=0;i<poly.length;i++) {
        next[i]+=poly[i]; next[i+2*f]+=poly[i];
      }
      poly=next; span+=f;
    }
    for(let i=0;i<poly.length;i++) h[mass-span+i]+=poly[i];
  }
  return orderFromHistogram(h,mass);
}
function conditioned(rows,adaptive) {
  const terms=signatures(rows);
  if(adaptive && terms.length) {
    const order=lowOrder(terms,3);
    if(order!==blind) return order;
  }
  return histogramOrder(terms);
}
function screened(rows) {
  if(!rows[0][0]) return blind;
  let coefficient=0n;
  for(let i=1;i<rows.length;i++) {
    if(!rows[i][0]) continue;
    let paths=0n;
    for(let j=1;j<rows[i].length;j++) paths+=BigInt(rows[i][j])*BigInt(rows[0][j]);
    coefficient+=paths*BigInt(rows[i][0]);
  }
  if(coefficient) return 4;
  return rows.length===2 ? twoSites(rows) : conditioned(rows,true);
}
// Full spin enumeration, using a Gray-code walk to update the cut energy.
// Sum the integer frequency histograms for H and for its one-bond flip.
function enumerate(rows) {
  const m=rows.length,n=rows[0].length,sites=m+n;
  assert.ok(sites<=24);
  const adj=Array.from({length:sites},()=>[]);
  let mass=0, energy=0;
  for(let i=0;i<m;i++) for(let j=0;j<n;j++) {
    const w=rows[i][j];
    if(w) {adj[i].push([m+j,w]); adj[m+j].push([i,w]);}
    mass+=Math.abs(w); energy+=w;
  }
  const spins=Array(sites).fill(1), h=new Int32Array(2*mass+1);
  // Global inversion gives identical energy pairs. Fix the last spin to +1.
  for(let step=0;step<2**(sites-1);step++) {
    if(step) {
      const i=31-Math.clz32(step & -step);
      for(const [j,w] of adj[i]) energy-=2*w*spins[i]*spins[j];
      spins[i]*=-1;
    }
    h[mass+energy]++;
    h[mass+energy-2*rows[0][0]*spins[0]*spins[m]]--;
  }
  return orderFromHistogram(Array.from(h,BigInt),mass);
}

function modelFromFrequencies(X,Y) {
  assert.equal(X.length,Y.length);
  // |a+b|=2X and |a-b|=2Y, target column has a0=b0=1.
  return [[1,...X.map((x,i)=>x+Y[i])],[1,...X.map((x,i)=>x-Y[i])]];
}
function compactEighth() {
  const seen=new Map();
  for(let c=0;c<=8;c++) for(let b=0;b<=c;b++) for(let a=0;a<=b;a++) {
    const values=[a,b,c], key=[2,4].map(k=>values.reduce((s,x)=>s+x**k,0)).join(',');
    if(seen.has(key)) return [seen.get(key),values];
    seen.set(key,values);
  }
  throw Error('no equal power sums in search range');
}
function binomialFamily(r) {
  const multiplicities=pascal(2*r)[2*r];
  const X=[],Y=[];
  for(let i=0;i<=2*r;i++) {
    const dest=(i%2) ? Y : X;
    for(let j=0;j<Number(multiplicities[i]);j++) dest.push(Math.abs(i-r));
  }
  return modelFromFrequencies(X,Y);
}
function verify() {
  const counts={cases:0,blind:0,orders:{}};
  function check(rows) {
    const expected=enumerate(rows);
    assert.equal(conditioned(rows,true),expected);
    assert.equal(conditioned(rows,false),expected);
    assert.equal(screened(rows),expected);
    if(rows.length===2) assert.equal(twoSites(rows),expected);
    counts.cases++;
    if(expected===blind) counts.blind++;
    else counts.orders[expected]=(counts.orders[expected]??0)+1;
    return expected;
  }
  assert.equal(check([[1,1,1],[1,1,-1]]),blind);
  assert.equal(check([[1,1,2],[1,6,-3]]),6);
  for(let pattern=0;pattern<3**9;pattern++) {
    let v=pattern;
    const rows=Array.from({length:3},()=>Array.from({length:3},()=>{
      const w=v%3-1; v=Math.floor(v/3); return w;
    }));
    if(rows[0][0]===1) check(rows);
  }
  const next=random(29311);
  for(let i=0;i<1200;i++) {
    const m=2+next()%4,n=2+next()%6;
    const rows=Array.from({length:m},()=>Array.from({length:n},()=>Number(next()%7)-3));
    rows[0][0]=1+next()%3; check(rows);
  }
  const [X,Y]=compactEighth(), compact=modelFromFrequencies(X,Y);
  assert.equal(check(compact),8);
  // Flip the target leaf and the next leaf instead. Both edges on each of
  // those two leaves cross the new probe cut; all other terms drop out.
  const alternate=[[compact[0][0],compact[1][0]],[compact[0][1],compact[1][1]]];
  assert.equal(enumerate(alternate),4);
  const family=[];
  for(let r=1;r<=8;r++) {
    const rows=binomialFamily(r), order=twoSites(rows);
    assert.equal(order,2*r+2);
    if(r<=2) assert.equal(enumerate(rows),order);
    if(r<=4) assert.equal(conditioned(rows,false),order);
    family.push({r,sites:2+rows[0].length,order});
  }
  return {counts,eighth:{X,Y,rows:compact,alternateCut:alternate,alternateOrder:4},family};
}
export {twoSites,screened};
if(import.meta.main) run();
function run() {
  const verified=verify();
  if(process.argv.includes('--verify')) console.log(JSON.stringify(verified,null,2));
  else {
    const inputs=[
      ['small-blind',[[1,1,1],[1,1,-1]]],
      ['compact-eighth',verified.eighth.rows],
      ['order-six-small',binomialFamily(2)],
      ['order-eight',binomialFamily(3)],
      ['order-ten',binomialFamily(4)],
    ];
    const next=random(19371);
    for(const [m,n] of [[4,8],[4,16],[4,80]]) {
      const rows=Array.from({length:m},()=>Array.from({length:n},()=>Number(next()%5)-2));
      rows[0][0]=2; inputs.push([`random-${m}x${n}`,rows]);
    }
    const bench=[];
    for(const [name,rows] of inputs) {
      const methods={conditionedHistogram:()=>conditioned(rows,false),conditionedAdaptive:()=>conditioned(rows,true),screened:()=>screened(rows)};
      if(rows.length===2) methods.twoSites=()=>twoSites(rows);
      if(rows.length+rows[0].length<=20) methods.spinHistogram=()=>enumerate(rows);
      const entries=Object.entries(methods), samples=Object.fromEntries(entries.map(([key])=>[key,[]]));
      const expected=entries[0][1]();
      for(let r=-1;r<7;r++) for(let j=0;j<entries.length;j++) {
        const [key,fn]=entries[(entries.length+r+j)%entries.length];
        const batch=rows.length+rows[0].length<=14 ? 50 : 1;
        const start=performance.now(); let value;
        for(let i=0;i<batch;i++) value=fn();
        const ms=(performance.now()-start)/batch;
        assert.equal(value,expected);
        if(r>=0) samples[key].push(ms);
      }
      const medians=Object.fromEntries(Object.entries(samples).map(([key,s])=>[key,s.toSorted((a,b)=>a-b)[3]]));
      const row={name,shape:[rows.length,rows[0].length],order:expected===blind?'blind':expected,medians,samples};
      bench.push(row); console.log(name,row.order,medians);
    }
    writeFileSync(new URL('signed-results.json',import.meta.url),JSON.stringify({
      node:process.version,cpu:cpus()[0].model,verified,bench
    },null,2)+'\n');
  }
}
