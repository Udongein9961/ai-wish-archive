import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import { evaluate, leadingTerms, moduli, permitsResidue, quadraticCoefficients, roots, signedJet, varianceDifference, verify } from './check-four-long-spine.mjs';
import { cubicQuadraticSeries } from './cubic-quadratic-jet.mjs';
import { refineQuadraticChart } from './quadratic-affine-refinement.mjs';
import { fieldThirteen } from './six-spine-coefficient-data.mjs';

const cutoff=6;
const degree=7;
const mod=(n,m)=>(n%m+m)%m;
const zero=[0n,0n], one=[1n,0n], omega=[0n,1n], alpha=[1n,-1n];
const add=([a,b],[c,d])=>[a+c,b+d];
const multiply=([a,b],[c,d])=>[a*c-b*d,a*d+b*c-b*d];
const constant=x=>[x,zero,zero,zero,zero,zero];
const plus=(a,b)=>a.map((x,i)=>add(x,b[i]));
const times=(a,b)=>a.map((_,i)=>a.slice(0,i+1).reduce((sum,x,j)=>add(sum,multiply(x,b[i-j])),zero));
function power(a,n) {
  let out=constant(one);
  for(let i=0;i<n;i++) out=times(out,a);
  return out;
}
const q=[omega,alpha,zero,zero,zero,zero];
const G=plus(constant(one),plus(power(q,2),power(q,3)));
function directSeries(poly) {
  return poly.reduceRight((series,c)=>plus(times(series,q),constant([c,0n])),constant(zero));
}

const stencils=new Map();
function makeStencil(representatives,minimum=degree,maximum=degree+2) {
  const mask=representatives.map(e=>Math.min(e,cutoff));
  const key=[minimum,maximum,...mask].join();
  if(stencils.has(key)) return stencils.get(key);
  const retained=[];
  function visit(word,weight) {
    if(word.length===mask.length) {
      if(weight>=minimum) retained.push({word,weight});
      return;
    }
    for(let color=0;color<4;color++) {
      if(color===word.at(-1) || (color===0 && mask[word.length]===cutoff)) continue;
      const total=weight+(color===0 ? mask[word.length] : color);
      if(total<=maximum) visit([...word,color],total);
    }
  }
  visit([],0);
  stencils.set(key,retained);
  return retained;
}
function ninth(stencil,leaves) {
  let value=0n;
  for(const {word,weight} of stencil) {
    if(weight===9) { value++; continue; }
    const loads=[0n,0n,0n,0n];
    for(const [i,c] of word.entries()) loads[c]+=leaves[i];
    const L=loads[0]+loads[2]+loads[3];
    value+=weight===8 ? L : L*(L-1n)/2n+loads[0]+loads[1]+loads[3];
  }
  return value;
}
function liftedParity(forms,parity) {
  return forms.map(([base,...coefficients])=>[
    coefficients.reduce((n,c,i)=>n+c*parity[i],base),...coefficients.map(c=>2n*c)
  ]);
}
function phaseRepresentative(forms,rep) {
  return forms.map(([base],i)=>rep[i]<cutoff?rep[i]:1+Number(mod(base-1n,12n)));
}
function congruenceFails(polys,dimension) {
  return moduli.some(m=>(dimension<=4||m<=4)&&!permitsResidue(polys,m,dimension));
}

const args=process.argv.slice(2).map(Number);
const lengths=args.length?args:[7,8,9,10];
let open=0;
for(const length of lengths) {
  assert([7,8,9,10].includes(length));
  const stats={lattices:0,variance:0,parity:0,finiteField:0,refined:0,open:0,independent:0};
  const outcomes={};
  const examples=[];
  const openByLeading={};
  const commonScale=power(G,length-6);
  const report=verify(length,{
    shorterLength:6,minimum:degree,maximum:degree,cutoff,refineKey:true,
    onLattice(leftRep,rightRep,{dimension},[left,right]) {
      stats.lattices++;
      const variance=quadraticCoefficients(parameters=>[
        varianceDifference(left.map(row=>evaluate(row,parameters)),right.map(row=>evaluate(row,parameters)))
      ],dimension);
      if(congruenceFails(variance,dimension)) { stats.variance++; return; }
      const xStencil=makeStencil(leftRep),yStencil=makeStencil(rightRep);
      if(stats.independent<12) for(const [rep,stencil] of [[leftRep,xStencil],[rightRep,yStencil]]) {
        const actual=specialization(rep.map(e=>e+1));
        assert.equal(ninth(stencil,rep.map(BigInt)),actual[9]);
        const normalized=cubicQuadraticSeries(rep.map(BigInt),rep,rep.map(e=>e>=cutoff),5);
        assert.deepEqual(times(normalized,power(G,rep.reduce((sum,e)=>sum+e,0))),directSeries(actual));
        const evals=[2n,3n,4n,5n,6n,7n,8n].map(point=>Number(
          actual.reduceRight((v,c)=>(point*v+c)%13n,0n)));
        assert.deepEqual(fieldThirteen(rep),evals);
        stats.independent++;
      }
      const xVary=leftRep.map(e=>e>=cutoff),yVary=rightRep.map(e=>e>=cutoff);
      const basic=(a,b)=>[varianceDifference(a,b),ninth(xStencil,a)-ninth(yStencil,b),
        ...roots.flatMap(root=>{
          const lhs=signedJet(a,root),rhs=signedJet(b,root);
          return lhs.map((x,i)=>x-rhs[i]);
        })];
      const stronger=(a,b)=>{
        const A=times(commonScale,cubicQuadraticSeries(a,leftRep,xVary,5));
        const B=cubicQuadraticSeries(b,rightRep,yVary,5);
        const BHigh=B.slice(4).flat();
        return [...basic(a,b),...A.slice(4).flat().map((v,i)=>v-BHigh[i])];
      };
      for(let mask=0;mask<2**dimension;mask++) {
        stats.parity++;
        const bits=Array.from({length:dimension},(_,i)=>BigInt(mask>>i&1));
        const l=liftedParity(left,bits),r=liftedParity(right,bits);
        if(fieldThirteen(phaseRepresentative(l,leftRep)).join()!==fieldThirteen(phaseRepresentative(r,rightRep)).join()) {
          stats.finiteField++;
          continue;
        }
        const chart=refineQuadraticChart(l,r,{
          lowerLeft:leftRep,lowerRight:rightRep,invariantDifference:stronger
        });
        for(const [reason,count] of Object.entries(chart.outcomes)) outcomes[reason]=(outcomes[reason]??0)+count;
        if(chart.proved) stats.refined++;
        else {
          stats.open+=chart.remainders.length;
          const leading=leadingTerms(leftRep)[1];
          openByLeading[leading]=(openByLeading[leading]??0)+chart.remainders.length;
          if(examples.length<8) for(const remainder of chart.remainders)
            if(examples.length<8) examples.push({leading,leftRep,rightRep,...remainder});
        }
      }
    }
  });
  console.log(JSON.stringify({length,...report,refinement:stats,outcomes,openByLeading}));
  if(examples.length) console.log(JSON.stringify(examples,(key,value)=>typeof value==='bigint'?value.toString():value));
  open+=stats.open;
}
assert.equal(open,0);
