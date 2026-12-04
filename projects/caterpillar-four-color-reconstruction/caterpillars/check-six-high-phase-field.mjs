import assert from 'node:assert/strict';
import { pathToFileURL } from 'node:url';
import { readJsonlObjects } from './read-jsonl-objects.mjs';
import { specialization } from './coloring-polynomial.mjs';
import { integerLattice, rationalSystem, roots, signedJet } from './check-four-long-spine.mjs';
import { addEquation, gcd, substitute } from './verify-seven-mark-energy.mjs';
import { unitLiftRows } from './leaf-exponent-lifting.mjs';

const residue = (x,m) => (x%m+m)%m;
const sum = (a,b) => a+b;
const tableCache = new Map();

function fieldTables(prime) {
  if (tableCache.has(prime)) return tableCache.get(prime);
  assert(Number.isSafeInteger(prime)&&prime>=3&&prime<=257 &&
    !Array.from({length:Math.floor(Math.sqrt(prime))-1},(_,i)=>i+2)
    .some(divisor=>prime%divisor===0));
  const period=prime-1, tables=[];
  for(let q=2;q<prime;q++) {
    const colors=[1,q,q*q%prime,q*q%prime*q%prime], total=colors.reduce(sum);
    const table=new Uint32Array(4*period);
    for(const [c,color] of colors.entries()) {
      const factor=(total-color)%prime;
      for(let e=1,power=factor;e<=period;e++,power=power*factor%prime)
        table[4*(e%period)+c]=color*power%prime;
    }
    tables.push(table);
  }
  tableCache.set(prime,tables);
  return tables;
}

function evaluation(digits,offset,prime,table) {
  let index=4*digits[offset];
  let a=table[index], b=table[index+1], c=table[index+2], d=table[index+3];
  for(let j=offset+1;j<offset+6;j++) {
    const total=a+b+c+d;
    index=4*digits[j];
    a=table[index]*(total-a)%prime;
    b=table[index+1]*(total-b)%prime;
    c=table[index+2]*(total-c)%prime;
    d=table[index+3]*(total-d)%prime;
  }
  return (a+b+c+d)%prime;
}

export function foldEndpointOptions(digits,period) {
  const options=new Map();
  function visit(nodes,removed) {
    if(removed.length) {
      const key=nodes.map(n=>[n.i,n.offset].join(':')).join();
      if(options.has(key)) return;
      options.set(key,{removed:removed.slice().sort((a,b)=>a.i-b.i),nodes});
    }
    if(nodes.length===1) return;
    for(const index of [0,nodes.length-1]) {
      const node=nodes[index];
      if(node.e!==0) continue;
      const next=nodes.filter((_,i)=>i!==index);
      const j=index===0?0:next.length-1;
      next[j]={...next[j],e:(next[j].e+1)%period,offset:next[j].offset+1};
      visit(next,[...removed,node]);
    }
  }
  visit(digits.map((e,i)=>({e,i,offset:0})),[]);
  return [...options.values()].sort((a,b)=>b.nodes.length-a.nodes.length);
}

export function hasFullColumnRank(input,width,prime) {
  const rows=input.map(row=>row.slice());
  function inverse(a) {
    for(let b=1;b<prime;b++) if(a*b%prime===1) return b;
    throw new Error('Missing inverse in the modular rank calculation');
  }
  for(let j=0;j<width;j++) {
    const pivot=rows.findIndex((row,i)=>i>=j&&row[j]!==0);
    if(pivot<0) return false;
    [rows[j],rows[pivot]]=[rows[pivot],rows[j]];
    const scale=inverse(rows[j][j]);
    for(let i=j+1;i<rows.length;i++) {
      const multiplier=rows[i][j]*scale%prime;
      if(multiplier===0) continue;
      for(let k=j;k<width;k++) rows[i][k]=residue(rows[i][k]-multiplier*rows[j][k],prime);
    }
  }
  return true;
}

export function integralKernel(columns,width) {
  let equations=[];
  for(const col of columns) {
    const form=[0n,...col];
    if(substitute(equations,form,1n).exponent.every(v=>v===0n)) continue;
    equations=addEquation(equations,form);
    assert(equations);
  }
  const {basis,dimension}=integerLattice(equations,width);
  return Array.from({length:dimension},(_,j)=>basis.map(row=>row[j+1]));
}

function normalDirections(a,b,opponent,forms) {
  const [x,y]=[forms.slice(0,6),forms.slice(6)], width=x[0].length;
  const toFixed=(node,vector)=>vector[node.i].map((v,j)=>v+(j===0?BigInt(node.offset):0n));
  const projected=y.map(()=>null);
  for(const node of b.removed) projected[node.i]=toFixed(node,y);
  for(const [i,node] of a.nodes.entries()) {
    const other=opponent[i], left=toFixed(node,x), right=toFixed(other,y);
    projected[other.i]=right.map((v,j)=>v-left[j]);
  }
  const normal=[...a.removed.map(node=>toFixed(node,x)),...projected];
  const columns=Array.from({length:width},(_,j)=>normal.map(row=>row[j]));
  return integralKernel(integralKernel(columns,normal.length),normal.length);
}

function localCertificate(digits,prime,period,liftCache,directionCache,forms,allowIdentity) {
  const left=digits.slice(0,6), right=digits.slice(6);
  const get=x=>{
    const key=x.join();
    if(!liftCache.has(key)) liftCache.set(key,unitLiftRows(x,period,prime));
    return liftCache.get(key);
  };
  const A=foldEndpointOptions(left,period), B=foldEndpointOptions(right,period);
  if(allowIdentity) {
    const own=digits=>({removed:[],nodes:digits.map((e,i)=>({e,i,offset:0}))});
    A.unshift(own(left));
    B.unshift(own(right));
  }
  function test(a,b,opponent) {
    const L=get(left), R=get(right);
    const rows=L.map((row,i)=>[...a.removed.map(j=>row[j.i]),...R[i].map(v=>-v)]
      .map(v=>residue(v,prime)));
    const key=[a.removed,b.removed,a.nodes,opponent]
      .map(list=>list.map(n=>[n.i,n.offset].join(':')).join(',')).join('|');
    if(!directionCache.has(key)) directionCache.set(key,normalDirections(a,b,opponent,forms));
    const basis=directionCache.get(key).map(col=>col.map(n=>Number(residue(n,BigInt(prime)))));
    const projected=rows.map(row=>basis.map(col=>
      residue(row.reduce((sum,v,j)=>sum+v*col[j],0),prime)));
    return hasFullColumnRank(projected,basis.length,prime);
  }
  for(const a of A) for(const b of B) {
    if(a.nodes.length!==b.nodes.length) continue;
    for(const opponent of [b.nodes,b.nodes.toReversed()])
      if(opponent.every((v,i)=>v.e===a.nodes[i].e)&&test(a,b,opponent))
        return a.removed.length?'folded':'identical';
  }
  return null;
}

// The row constants may be signed. Physical exponents are positive, so
// residue zero represents a positive multiple of the field's group order.
export function highPhaseFieldScreen(left,right,{primes=[37,61,73,97],budget=10_100_000,
  allowIdentity=false, extraIdentity}={}) {
  assert(left.length===6&&right.length===6);
  assert(Number.isSafeInteger(budget)&&budget>=1);
  const rows=[...left,...right], width=rows[0].length;
  assert(rows.every(row=>row.length===width));
  const trials=[];
  const directionCache=new Map();
  for(const prime of primes) {
    const period=prime-1, M=BigInt(period);
    const digits=rows.map(row=>Number(residue(row[0],M)));
    const columns=Array.from({length:width-1},(_,j)=>
      rows.map(row=>Number(residue(row[j+1],M))));
    const orders=columns.map(col=>period/Number(col.map(BigInt).reduce(gcd,M)));
    const total=orders.reduce((a,b)=>a*BigInt(b),1n);
    if(total>BigInt(budget)) {
      trials.push({prime,cases:total.toString(),skipped:true});
      continue;
    }
    const cases=Number(total);
    const tables=fieldTables(prime);
    let examined=0, matches=0, folded=0, identical=0, second=0;
    const liftCache=new Map();
    const extraCache=new Map();
    const firstCollision=[];
    function visit(k) {
      if(k===columns.length) {
        examined++;
        for(const table of tables)
          if(evaluation(digits,0,prime,table)!==evaluation(digits,6,prime,table)) return;
        const result=localCertificate(digits,prime,period,liftCache,directionCache,rows,allowIdentity);
        if(result==='folded') {folded++;return;}
        if(result==='identical') {identical++;return;}
        if(allowIdentity&&extraIdentity) {
          const phase=digits.slice(0,6);
          if(phase.every((e,i)=>e===digits[i+6])||phase.every((e,i)=>e===digits[11-i])) {
            const key=phase.join();
            if(!extraCache.has(key)) extraCache.set(key,extraIdentity(phase,period,prime));
            if(extraCache.get(key)) {second++;return;}
          }
        }
        matches++;
        if(firstCollision.length===0) firstCollision.push(...digits);
        return;
      }
      const col=columns[k];
      for(let j=0;j<orders[k];j++) {
        visit(k+1);
        for(let i=0;i<digits.length;i++) {
          digits[i]+=col[i];
          if(digits[i]>=period) digits[i]-=period;
        }
      }
    }
    visit(0);
    assert.equal(examined,cases);
    trials.push({prime,cases,matches,folded,...(allowIdentity?{identical,second}:{}),...(matches?{firstCollision}:{})});
    if(matches===0) return {excluded:true,trials};
  }
  return {excluded:false,trials};
}

function chartData(leaves) {
  const x=leaves.map(BigInt), [a,b,c,d,e,f]=x;
  const r=signedJet(x,roots[0]), i=signedJet(x,roots[1]);
  return {
    signed:[...r.slice(0,2),...i.slice(0,2)],
    affine:[a+c+e,b+d+f,2n*(b+e)+c+d,...r.slice(2,4),...i.slice(2,4)],
  };
}

export function highPhaseAffineChart(left,right) {
  assert([...left,...right].every(e=>Number.isSafeInteger(e)&&e>=7));
  const L=chartData(left), R=chartData(right);
  if(L.signed.some((v,i)=>v!==R.signed[i])) return null;
  function columns(x,origin) {
    return [origin,x.map((e,j)=>chartData(x.with(j,e+12)).affine.map((v,i)=>v-origin[i]))];
  }
  const [status,equations,count]=rationalSystem(columns(left,L.affine),columns(right,R.affine));
  if(status!=='survived') return null;
  const chart=integerLattice(equations,count);
  if(!chart) return null;
  const forms=[...left,...right].map((e,i)=>chart.basis[i].map((v,j)=>12n*v+(j===0?BigInt(e):0n)));
  return [forms.slice(0,6),forms.slice(6)];
}

function example() {
  const left=[7,11,15,8,12,9], right=[13,16,8,15,7,15];
  let direct=0;
  for(const prime of [37,61,73,97]) {
    const period=prime-1, fields=fieldTables(prime);
    const exponents=[period,8,period+3,11,period-1,15];
    const digits=exponents.map(e=>e%period);
    const polynomial=specialization(exponents.map(e=>e+1));
    for(const [j,table] of fields.entries()) {
      const q=BigInt(j+2), p=BigInt(prime);
      const value=polynomial.reduceRight((v,c)=>(q*v+c)%p,0n);
      assert.equal(evaluation(digits,0,prime,table),Number(value));
      direct++;
    }
  }
  console.log(JSON.stringify({direct}));
  for(const [orientation,opponent] of [[0,right],[1,right.toReversed()]]) {
    const chart=highPhaseAffineChart(left,opponent);
    const report=chart?highPhaseFieldScreen(...chart,{primes:[61]}):{excluded:true,trials:[]};
    assert(report.excluded);
    console.log(JSON.stringify({left,opponent,orientation,dimension:chart&&chart[0][0].length-1,...report}));
  }
  const foldedPair=[[19,8,44,30,59,60],[60,30,44,8,18,60]];
  const polynomials=foldedPair.map(a=>specialization(a.map(e=>e+1)));
  const agrees=(q,m)=>polynomials.map(poly=>poly.reduceRight((v,c)=>(v*q+c)%m,0n))
    .every((v,_,out)=>v===out[0]);
  assert(Array.from({length:59},(_,i)=>BigInt(i+2)).every(q=>agrees(q,61n)));
  assert(Array.from({length:121},(_,i)=>BigInt(i+1)).some(q=>!agrees(q,61n**2n)));
  const result=highPhaseFieldScreen(...foldedPair.map(a=>a.map(e=>[BigInt(e)])),{primes:[61]});
  assert(result.excluded&&result.trials[0].folded===1);
  console.log(JSON.stringify({foldedPair,...result}));
}

function input(path) {
  const reports=[];
  for(const {record:item} of readJsonlObjects(path)) {
    if(!item.x||!item.y||!item.left||!item.right||
      item.left.some(e=>e<7)||item.right.some(e=>e<7)) continue;
    const [x,y]=[item.x,item.y].map(forms=>forms.map(row=>row.map(BigInt)));
    const result=highPhaseFieldScreen(x,y);
    reports.push(result);
    console.log(JSON.stringify({left:item.left,right:item.right,...result}));
  }
  console.log(JSON.stringify({total:reports.length,excluded:reports.filter(r=>r.excluded).length}));
}

if(process.argv[1]&&pathToFileURL(process.argv[1]).href===import.meta.url) {
  if(process.argv[2]) input(process.argv[2]);
  else example();
}
