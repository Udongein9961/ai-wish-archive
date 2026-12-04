import assert from 'node:assert/strict';
import { add, multiplyByColors, specialization, spineTwoColors } from './coloring-polynomial.mjs';

// A pair [a,b] is a+b*omega, with omega^2+omega+1=0.
const zero = [0n, 0n];
const one = [1n, 0n];
const omega = [0n, 1n];
const omega2 = [-1n, -1n];
const r = [0n, -1n];
const omegas = [one, omega, omega2];
const scale = ([a, b], k) => [a * BigInt(k), b * BigInt(k)];
const sum = ([a, b], [c, d]) => [a+c, b+d];
const prod = ([a, b], [c, d]) => [a*c-b*d, a*d+b*c-b*d];
const same = (u, v) => u[0] === v[0] && u[1] === v[1];
const c2TimesThree = scale(prod(omega, sum(one, scale(omega, 2))), 2);
const mod6 = n => (n % 6 + 6) % 6;

function rootPower(k) {
  let result = one;
  for (let j = 0; j < mod6(k); j++) result = prod(result, r);
  return result;
}

function taylor(poly, order) {
  const result = Array(order+1).fill(zero);
  for (let i = 0; i < poly.length; i++) {
    let choose = 1n;
    for (let j = 0; j <= Math.min(i, order); j++) {
      result[j] = sum(result[j], scale(omegas[(i-j)%3], poly[i] * choose));
      choose = choose * BigInt(i-j) / BigInt(j+1);
    }
  }
  return result;
}

function dividePhi(poly) {
  const remaining = poly.slice();
  if (remaining.length < 3) return null;
  const quotient = Array(remaining.length-2);
  for (let i = remaining.length-1; i >= 2; i--) {
    quotient[i-2] = remaining[i];
    remaining[i-1] -= remaining[i];
    remaining[i-2] -= remaining[i];
  }
  return remaining[0] === 0n && remaining[1] === 0n ? quotient : null;
}

function unshiftedCommon(exponent, leaves, e) {
  let poly = multiplyByColors([1n], [exponent+e, exponent+3]);
  for (let i = 0; i < leaves; i++) poly = multiplyByColors(poly, [0, 1, 3]);
  return poly;
}

function jetProduct(a, b) {
  return a.map((_, i) => a.slice(0, i+1).reduce((acc, x, j) => sum(acc, prod(x, b[i-j])), zero));
}

function recoverMinimum(poly, length, A, B) {
  const U = A+B;
  if (length === 1) return [U, 1, 0];
  const s = Math.floor(length/2);
  const residual = add(poly, spineTwoColors(length, A, B).map(c => -c));
  while (residual.at(-1) === 0n) residual.pop();
  const quotients = [residual];
  for (let next; (next = dividePhi(quotients.at(-1)));) quotients.push(next);
  const nu = quotients.length-1;
  const odd = length % 2 === 1;
  let e = nu;
  if (odd) {
    if (mod6(A-B) === 1 && mod6(nu) === 3) e = nu-2;
  } else if (mod6(nu) === 2) {
    if (s % 6) {
      if (mod6(A-s) === 0) e = nu-1;
      else assert.equal(mod6(A-2*s), 0);
    } else {
      const atRoot = taylor(quotients[nu], 0)[0];
      let Hpow = one;
      for (let i = 0; i < U-nu; i++) Hpow = prod(Hpow, sum(one, scale(omega2, -1)));
      const candidates = Array.from({length: 2*length-2}, (_, i) => i+1);
      if (candidates.some(count => same(atRoot, scale(Hpow, -count)))) e = nu-1;
      else assert(candidates.some(count => same(atRoot, scale(Hpow, count))));
    }
  }

  const X = rootPower(e);
  const Xprev = rootPower(e*(s-1));
  const V = U-e;
  const isPlus = same(X, omega);
  const isMinus = same(X, r);
  const order = odd && (isPlus || isMinus) ? 2 : 1;
  const common = taylor(unshiftedCommon(odd ? 3*s : 3*s-2, V, e), order);
  // An empty side has one coloring, half of the formal even-side formula.
  const actual = taylor(quotients[e], order).map(x => scale(x, 6));
  if (!odd) {
    const term = [scale(prod(Xprev, sum(X, omega)), 6), scale(Xprev, 6)];
    const perSite = jetProduct(term, common);
    const matches = Array.from({length: 2*length-2}, (_, i) => i+1).filter(count =>
      actual.every((x, j) => same(x, scale(perSite[j], count))));
    assert.equal(matches.length, 1, `length=${length} A=${A} B=${B} nu=${nu} e=${e}, actual=${actual}, perSite=${perSite}`);
    return [e, matches[0]];
  }

  const Xs = prod(Xprev, X);
  const evenPair = [scale(Xs, 12), zero, scale(prod(Xs, c2TimesThree), 2*V)].slice(0, order+1);
  const rootSum = sum(X, omega);
  const oddPair = [scale(prod(prod(Xprev, omega2), prod(rootSum, rootSum)), 3),
    scale(prod(Xprev, sum(one, scale(prod(prod(X, X), omega), -1))), 3)];
  if (order === 2) oddPair.push(sum(scale(prod(Xprev, omega2), 3), isPlus ? evenPair[2] : zero));
  const evenWeights = jetProduct(evenPair, common);
  const oddWeights = jetProduct(oddPair, common);
  const matches = [];
  for (let a = 0; a <= 2*s; a++) {
    for (let b = 0; b <= 2*s; b += 2) {
      if (actual.every((x, j) => same(x, sum(scale(evenWeights[j], a), scale(oddWeights[j], b))))) {
        matches.push([e, a, b/2]);
      }
    }
  }
  assert.equal(matches.length, 1);
  return matches[0];
}

let checked = 0;
for (let k = 0; k < 6; k++) {
  const minimum = 5 + mod6(k-5);
  for (let length = 1; length <= 13; length++) {
    for (let pattern = 0; pattern < Math.min(length+1, 5); pattern++) {
      const leaves = Array.from({length}, (_, i) => i === pattern%length || (i+pattern)%4 === 0
        || (pattern === 4 && i < 2) ? minimum : minimum + 6 * (1 + (i+pattern)%3));
      const odd = leaves.reduce((sum, e, i) => sum + (i%2 ? 0 : e), 0);
      const even = leaves.reduce((sum, e, i) => sum + (i%2 ? e : 0), 0);
      const weights = leaves.map((e, i) => e !== minimum ? 0 : (i === 0 || i === length-1 ? 1 : 2));
      const oddMin = weights.reduce((sum, w, i) => sum + (i%2 ? 0 : w), 0);
      const evenMin = weights.reduce((sum, w, i) => sum + (i%2 ? w : 0), 0);
      const expected = length%2 ? [minimum, oddMin, evenMin/2] : [minimum, oddMin+evenMin];
      const poly = specialization(leaves.map(e => e+1));
      assert.deepEqual(recoverMinimum(poly, length, odd, even), expected);
      checked++;
    }
  }
}
console.log(`Recovered the minimum and its allowed location counts in ${checked} exact cyclotomic cases.`);
