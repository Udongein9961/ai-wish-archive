import assert from 'node:assert/strict';

const degree = 5;
const zero = [0n,0n], one = [1n,0n];
const omega = [0n,1n], alpha = [1n,-1n];
const phases = [[1n,0n],[1n,1n],[0n,1n],[-1n,0n],[-1n,-1n],[0n,-1n]];
const add = ([a,b],[c,d]) => [a+c,b+d];
const multiply = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c-b*d];
const scale = (n,[a,b]) => [n*a,n*b];
const constant = c => [c,...Array(degree).fill(zero)];
const plus = (a,b) => a.map((x,i)=>add(x,b[i]));
function times(a,b) {
  const out=constant(zero);
  for (let i=0;i<=degree;i++) for (let j=0;j<=degree-i;j++)
    out[i+j]=add(out[i+j],multiply(a[i],b[j]));
  return out;
}
function power(a,n) {
  let out=constant(one);
  for (let i=0;i<n;i++) out=times(out,a);
  return out;
}
function inverse(a) {
  assert.deepEqual(a[0],one);
  const out=constant(one);
  for (let i=1;i<=degree;i++) for (let j=1;j<=i;j++)
    out[i]=add(out[i],scale(-1n,multiply(a[j],out[i-j])));
  return out;
}
const q = [omega,alpha,...Array(degree-1).fill(zero)];
const colors = Array.from({length:4},(_,i)=>power(q,i));
const factors = colors.map((_,i)=>colors.filter((_,j)=>j!==i).reduce(plus));
function byAlpha(a) {
  return a.map(t=>multiply(t,[2n,1n]).map(v=>{
    assert.equal(v%3n,0n);
    return v/3n;
  }));
}
const divisor = inverse(byAlpha(factors[1]));
const ratios = factors.map(a=>times(byAlpha(a),divisor));
assert.deepEqual(ratios[2].slice(0,2),[phases[1],zero]);
const reducedR = ratios[2].map(c=>multiply(c,phases[5]));
const square = multiply(reducedR[2],reducedR[2]);
const product = multiply(reducedR[2],reducedR[3]);
const fixed = ratios.map((ratio,c)=>
  Array.from({length:degree+1},(_,i)=>times(colors[c],power(ratio,i))));

// A variable site must have actual leaf count strictly greater than order,
// so exceptional colors at that site make no contribution. The expression
// extends as a quadratic to signed integer substitutions in affine charts.
export function cubicQuadraticSeries(leaves, representatives, variable, order=4) {
  assert(order===4||order===5);
  let state;
  for (let i=0;i<leaves.length;i++) {
    const e=leaves[i], e0=representatives[i];
    const index=Number((e%6n+6n)%6n);
    const phase=phases[index];
    const choose=e*(e-1n)/2n;
    const ratio2=[phase,zero,scale(e,reducedR[2]),scale(e,reducedR[3]),
      add(scale(e,reducedR[4]),scale(choose,square)),
      add(scale(e,reducedR[5]),scale(2n*choose,product))];
    for (let j=2;j<ratio2.length;j++) ratio2[j]=multiply(ratio2[j],phase);
    const local2=times(colors[2],ratio2);
    const local=colors.map((_,c)=>{
      if (c===1) return colors[1];
      if (c===2) return local2;
      if (variable[i]) {
        assert(e0>order);
        return constant(zero);
      }
      if (e0>order) return constant(zero);
      return fixed[c][e0];
    });
    const previous = state;
    state=local.map((a,c)=>previous ? times(a,previous.filter((_,j)=>j!==c).reduce(plus)) : a);
  }
  return state.reduce(plus).slice(0,order+1);
}

export function cubicQuadraticJet(leaves, representatives, variable, order=4) {
  return cubicQuadraticSeries(leaves,representatives,variable,order)[order];
}
