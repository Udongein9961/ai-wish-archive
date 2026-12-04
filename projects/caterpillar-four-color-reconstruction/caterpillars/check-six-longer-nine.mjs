import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';
import {
  evaluate, leadingTerms, moduli, periodicFingerprint, permitsResidue, quadraticCoefficients, roots, signedJet,
  varianceDifference, verify,
} from './check-four-long-spine.mjs';
import { coefficientsThrough, fieldThirteen } from './six-spine-coefficient-data.mjs';
import { cubicQuadraticSeries } from './cubic-quadratic-jet.mjs';
import { refineQuadraticChart } from './quadratic-affine-refinement.mjs';
import { chartLiftingObstruction } from './leaf-exponent-chart-lifting.mjs';

const cutoff = process.env.SIX_SPINE_CUTOFF_FOUR ? 4 : 5;
const degree = 9;
const zero = [0n,0n], one = [1n,0n];
const add = ([a,b],[c,d]) => [a+c,b+d];
const multiply = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c-b*d];
const constant = a => [a,zero,zero,zero,zero];
const product = (a,b) => a.map((_,i) =>
  a.slice(0,i+1).reduce((v,c,j) => add(v,multiply(c,b[i-j])),zero));
const q = [[0n,1n],[1n,-1n],zero,zero,zero];
const q2 = product(q,q), q3 = product(q2,q);
const G = q2.map((v,i) => add(add(v,q3[i]),i ? zero : one));

function scalePower(n) {
  let out = constant(one);
  for (let i=0;i<n;i++) out = product(out,G);
  return out;
}

function* shortTemplates(prefix = []) {
  if (prefix.length === 6) {
    if (prefix.join() <= prefix.toReversed().join()) yield prefix;
    return;
  }
  for (let e=2;e<cutoff;e++) yield* shortTemplates([...prefix,e]);
  yield* shortTemplates([...prefix,-2]);
}

function shortScoreBounds() {
  const bounds = new Map();
  for (const pattern of shortTemplates()) {
    const base = pattern.map(e => e<0 ? cutoff : e);
    const [d,first,next] = leadingTerms(base);
    assert.equal(d,degree);
    const order = base.reduce((total,e) => total+e,base.length);
    const previous = bounds.get(first)??[Infinity,Infinity];
    bounds.set(first,[Math.min(previous[0],next-order),Math.min(previous[1],order)]);
  }
  assert.deepEqual([...bounds].sort((a,b) => a[0]-b[0]),[
    [2,[4,24]],[3,[17,23]],[4,[30,22]],[5,[45,22]],[6,[50,22]],[7,[67,21]],
    [8,[74,21]],[9,[91,21]],[10,[96,20]],[12,[104,20]],[13,[125,20]],[14,[130,20]],
    [16,[142,19]],[18,[170,19]],[20,[180,19]],[24,[220,18]],
  ]);
  return bounds;
}

function longTemplates(length) {
  const templates = new Map();
  function visit(prefix,previous,weight) {
    if (prefix.length === length) {
      const reverse = prefix.toReversed();
      const key = prefix.join(), reversedKey = reverse.join();
      if (key <= reversedKey) templates.set(key,prefix);
      else templates.set(reversedKey,reverse);
      return;
    }
    for (let c=1;c<=3;c++) {
      if (c!==previous&&weight+c<=degree) visit([...prefix,-1],c,weight+c);
    }
    if (previous===0) return;
    const end = prefix.length===0||prefix.length===length-1;
    for (let e=Number(end);e<cutoff&&weight+e<=degree;e++)
      visit([...prefix,e],0,weight+e);
  }
  visit([],null,0);
  return [...templates.values()];
}

function phaseRepresentative(forms,rep) {
  return forms.map(([base],i) => rep[i] < cutoff ? rep[i] :
    Number((base-1n)%12n+12n)%12+1);
}

function congruenceFails(quadratics,dimension) {
  return moduli.some(m => (dimension <= 4 || m <= 4) && !permitsResidue(quadratics,m,dimension));
}

function stencilThroughEleven(rep) {
  const stencil = [];
  let stable = true;
  function visit(word,weight) {
    const i = word.length;
    if (i===rep.length) {
      if (word.some((c,j) => c===0&&rep[j]>=cutoff)) stable = false;
      stencil.push({word,weight});
      return;
    }
    for (let c=0;c<4;c++) {
      const next = weight+(c===0 ? rep[i] : c);
      if (c!==word.at(-1)&&next<=11) visit([...word,c],next);
    }
  }
  visit([],0);
  return stable ? stencil : null;
}

const args = process.argv.slice(2).map(Number);
const lengths = args.length ? args : [7,8,9,10,11,12,13,14];
const bounds = shortScoreBounds();
const points = [[9,2],[16,7],[49,44]];
const extraPeriodicKey = periodicFingerprint(points,cutoff);
for (let s=6;s<=14;s++) {
  const leaves = Array.from({length:s},(_,i) => i===0||i===s-1 ? 1 : (3*i+s)%(cutoff+6));
  for (const values of [leaves,leaves.map(e => e<cutoff ? e : e+6)]) {
    const polynomial = specialization(values.map(e => e+1));
    const actual = points.map(([m,q]) => polynomial.reduceRight((v,c) =>
      (v*BigInt(q)+c)%BigInt(m),0n)).join();
    assert.equal(extraPeriodicKey(leaves),actual);
  }
}
for (const length of lengths) {
  assert(Number.isInteger(length)&&length>=7&&length<=14);
  const scale = scalePower(length-6);
  const counts = {lattices:0,variance:0,parity:0,mod13:0,refined:0,extra:0,open:0};
  const outcome = {}, examples = [];
  const report = verify(length,{
    shorterLength:6, minimum:degree, maximum:degree, cutoff, refineKey:true, compactLong:true,
    leadingCoefficientRange:[2,24], extraPeriodicKey,
    shortTemplates:[...shortTemplates()], longTemplates:longTemplates(length),
    onProgress:process.env.SIX_SPINE_PROGRESS ? (stage,stats) =>
      console.log(JSON.stringify({stage,...stats,refinement:counts})) : undefined,
    canCompete(rep,[,first,next],sites,slopes) {
      const bound = bounds.get(first);
      if (bound===undefined) return false;
      if (slopes.some(slope => slope>1)) return true;
      const order = rep.reduce((total,e) => total+e,rep.length);
      const margin = next-order-bound[0];
      if (margin<0) return false;
      if (sites.length===0) return order>=bound[1];
      return slopes.includes(1)||order+margin>=bound[1];
    },
    onLattice(leftRep,rightRep,{dimension},[left,right]) {
      counts.lattices++;
      const variance = quadraticCoefficients(parameters => [varianceDifference(
        left.map(row => evaluate(row,parameters)),right.map(row => evaluate(row,parameters)))],dimension);
      if (congruenceFails(variance,dimension)) { counts.variance++; return; }
      const leftVary = leftRep.map(e => e>=cutoff), rightVary = rightRep.map(e => e>=cutoff);
      const quarticStable = [leftRep,rightRep].every(rep =>
        rep.every(e => e<cutoff||e>4));
      for (let mask=0;mask<2**dimension;mask++) {
        counts.parity++;
        const bits = Array.from({length:dimension},(_,i) => BigInt(mask>>i&1));
        const lift = rows => rows.map(row => [evaluate(row,bits),...row.slice(1).map(c => 2n*c)]);
        const l=lift(left), r=lift(right);
        if (fieldThirteen(phaseRepresentative(l,leftRep)).join() !==
            fieldThirteen(phaseRepresentative(r,rightRep)).join()) { counts.mod13++; continue; }
        const invariantDifference = (a,b) => {
            const values = [varianceDifference(a,b),...roots.flatMap(root => {
              const x = signedJet(a,root), y = signedJet(b,root);
              return x.map((v,i) => v-y[i]);
            })];
            if (quarticStable) {
              const s = product(scale,cubicQuadraticSeries(a,leftRep,leftVary,4))[4];
              const t = cubicQuadraticSeries(b,rightRep,rightVary,4)[4];
              values.push(s[0]-t[0],s[1]-t[1]);
            }
            return values;
        };
        const result = refineQuadraticChart(l,r,{
          lowerLeft:leftRep, lowerRight:rightRep, invariantDifference,
        });
        for (const [reason,n] of Object.entries(result.outcomes)) outcome[reason]=(outcome[reason]??0)+n;
        if (result.proved) { counts.refined++; continue; }
        const leftStencil = stencilThroughEleven(leftRep), rightStencil = stencilThroughEleven(rightRep);
        for (const {x,y} of result.remainders) {
          const next = refineQuadraticChart(x,y,{
            lowerLeft:leftRep, lowerRight:rightRep,
            invariantDifference:(a,b) => {
              const core = invariantDifference(a,b);
              if (leftStencil&&rightStencil) core.push(
                coefficientsThrough(leftStencil,a,11)[11]-coefficientsThrough(rightStencil,b,11)[11]);
              return core;
            },
            extraObstruction:(a,b,polys) => Boolean(chartLiftingObstruction(a,b,12,polys)),
          });
          if (next.proved) counts.extra++;
          else {
            counts.open+=next.remainders.length;
            if (examples.length<8) examples.push({leftRep,rightRep,leading:leadingTerms(leftRep)[1],
              dimension:next.remainders[0].dimension});
          }
        }
      }
    },
  });
  console.log(JSON.stringify({length,cutoff,...report,refinement:counts,outcome,examples}));
  assert.equal(counts.open,0);
}
