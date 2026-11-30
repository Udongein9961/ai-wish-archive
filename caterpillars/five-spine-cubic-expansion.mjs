import assert from 'node:assert/strict';

const zero = [0n, 0n];
const one = [1n, 0n];
const omega = [0n, 1n];
const alpha = [1n, -1n];
const phases = [[1n,0n],[1n,1n],[0n,1n],[-1n,0n],[-1n,-1n],[0n,-1n]];
const add = ([a,b],[c,d]) => [a+c,b+d];
const scale = (k,[a,b]) => [k*a,k*b];
const times = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c-b*d];

const colorsWithException = Array.from({ length: 5 }, (_, site) =>
  Array.from({ length: 16 }, (_, mask) => {
    let bit = 0;
    return Array.from({ length: 5 }, (_, i) => i===site ? 0 : 1+(mask >> bit++ & 1));
  }).filter(word => word.slice(1).every((color,i) => color!==word[i])).map(word => ({
    sum: word.reduce((total,color) => total+color,0),
    twos: word.flatMap((color,i) => color===2 ? [i] : [])
  })));

const colorsWithTwoExceptions = [];
for (let first=0;first<5;first++) for (let second=first+1;second<5;second++) {
  const words = Array.from({ length: 8 }, (_, mask) => {
    let bit = 0;
    return Array.from({ length: 5 }, (_, i) => i===first || i===second ? 0 : 1+(mask >> bit++ & 1));
  }).filter(word => word.slice(1).every((color,i) => color===0 || color!==word[i]));
  colorsWithTwoExceptions.push({
    first,second,
    ways: second===first+1 ? 2n : 4n,
    words: words.map(word => ({
      sum: word.reduce((total,color) => total+color,0),
      twos: word.flatMap((color,i) => color===2 ? [i] : [])
    }))
  });
}

// Use q = omega + (1-omega)x and truncate through minimum+3. For minimum
// at least four, two sites with colors from {0,3} vanish at this precision.
export function fiveSpineExpansion(minimum) {
  assert(minimum >= 3);
  const degree = minimum+3;
  const constant = x => [x,...Array(degree).fill(zero)];
  const plus = (a,b) => a.map((x,i) => add(x,b[i]));
  function multiply(a,b) {
    const out = constant(zero);
    for (let i=0;i<=degree;i++) for (let j=0;j<=degree-i;j++) {
      out[i+j] = add(out[i+j],times(a[i],b[j]));
    }
    return out;
  }
  function power(a,n) {
    let result = constant(one);
    for (let i=0;i<n;i++) result = multiply(result,a);
    return result;
  }
  function inverse(a) {
    assert.deepEqual(a[0],one);
    const out = constant(one);
    for (let i=1;i<=degree;i++) for (let j=1;j<=i;j++) {
      out[i] = add(out[i],scale(-1n,times(a[j],out[i-j])));
    }
    return out;
  }
  const q = [omega,alpha,...Array(degree-1).fill(zero)];
  const qPowers = Array.from({ length: Math.max(12,degree)+1 }, (_,i) => power(q,i));
  const G = plus(plus(qPowers[0],qPowers[2]),qPowers[3]);
  const H = plus(plus(qPowers[0],qPowers[1]),qPowers[3]);
  const F = plus(plus(qPowers[0],qPowers[1]),qPowers[2]);
  function divideByAlpha(a) {
    return a.map(z => times(z,[2n,1n]).map(coordinate => {
      assert.equal(coordinate % 3n,0n);
      return coordinate/3n;
    }));
  }
  const inverseG = inverse(divideByAlpha(G));
  const ratio = multiply(divideByAlpha(H),inverseG);
  const small = multiply(divideByAlpha(F),inverseG);
  assert.deepEqual(ratio.slice(0,2),[phases[1],zero]);
  assert.deepEqual(small[0],zero);
  const change = constant(zero);
  change[2] = times(phases[5],ratio[2]);
  change[3] = times(phases[5],ratio[3]);
  const factors = new Map();
  for (let e=minimum;e<=degree;e++) for (let s=4;s<=8;s++) {
    const base = multiply(multiply(plus(qPowers[e],qPowers[3]),power(small,e)),qPowers[s]);
    factors.set(`${e},${s}`,[base.slice(minimum),multiply(base,change).slice(minimum)]);
  }
  const secondLeading = minimum===3 ? power(small,6)[6] : zero;

  function remainder(leaves) {
    const out = [zero,zero,zero,zero];
    for (const [site,e] of leaves.entries()) {
      if (e>degree) continue;
      for (const { sum,twos } of colorsWithException[site]) {
        const exponent = twos.reduce((n,i) => n+leaves[i],0);
        const [base,slope] = factors.get(`${e},${sum}`);
        for (let i=0;i<4;i++) {
          const coefficient = add(base[i],scale(BigInt(exponent),slope[i]));
          out[i] = add(out[i],times(phases[exponent%6],coefficient));
        }
      }
    }
    if (minimum===3) for (const { first,second,ways,words } of colorsWithTwoExceptions) {
      if (leaves[first]!==3 || leaves[second]!==3) continue;
      for (const { sum,twos } of words) {
        const exponent = twos.reduce((n,i) => n+leaves[i],0);
        const coefficient = times(secondLeading,times(qPowers[6+sum][0],phases[exponent%6]));
        out[3] = add(out[3],scale(ways,coefficient));
      }
    }
    return out.flat();
  }

  function verify(leaves,polynomial) {
    const [a,b,c,d,e] = leaves;
    const A = a+c+e, B = b+d;
    const j = remainder(leaves);
    const contribution = constant(zero);
    for (let i=0;i<4;i++) contribution[minimum+i] = j.slice(2*i,2*i+2);
    const alternate = plus(multiply(qPowers[7],power(ratio,B)),multiply(qPowers[8],power(ratio,A)));
    const expected = multiply(power(G,A+B),plus(contribution,alternate));
    const actual = polynomial.reduceRight((acc,p) => plus(multiply(acc,q),constant([p,0n])),constant(zero));
    assert.deepEqual(actual,expected);
  }

  return { remainder, verify };
}
