import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';

const indicator = (a, b) => Number(a === b);
const binom2 = n => n * (n-1) / 2;
const words = Array.from({ length: 256 }, (_, n) =>
  [n % 4, (n >> 2) % 4, (n >> 4) % 4, n >> 6]).filter(
  word => word.slice(1).every((color, i) => color !== word[i]));

function lowCoefficients(leaves) {
  const result = Array(7).fill(0);
  for (const word of words) {
    let degree = 0;
    let linear = 0;
    let quadratic = 0;
    let cubic = 0;
    for (const [i, color] of word.entries()) {
      const e = leaves[i];
      degree += color === 0 ? e : color;
      if (color !== 1) linear += e;
      if (color !== 2) quadratic += e;
      if (color === 1 || color === 2) cubic += e;
      else cubic -= e;
    }
    if (degree <= 6) result[degree]++;
    if (degree <= 5) result[degree+1] += linear;
    if (degree <= 4) result[degree+2] += binom2(linear) + quadratic;
    if (degree <= 3) result[degree+3] += binom2(linear)*(linear-2)/3 + linear*quadratic + cubic;
  }
  return result;
}

function variance(leaves) {
  const [a,b,c,d] = leaves.map(e => e-3);
  return 27*(a*a+b*b+c*c+d*d)-18*(a*b+b*c+c*d)+6*(a*c+b*d)-2*a*d;
}

function defect(a,c,d) {
  return a - indicator(a,1)*(1+indicator(c,2)) - 2*indicator(c,1)
    - Number(a === 2 && c === 1) - indicator(d,3);
}

function correction(a,c,d) {
  return indicator(a,1)*(c+3) + indicator(a,2) + indicator(c,1)*(a+6)
    + 2*indicator(c,2) + 5*indicator(d,3) + indicator(d,4)
    + 5*indicator(a+c,3) + indicator(a+c,4);
}

function predictedQ6(a,c,d) {
  return binom2(c)+binom2(d)+4*a+3*(c+d)+8+correction(a,c,d);
}

let formulaChecks = 0;
let directChecks = 0;
for (let a = 1; a <= 17; a++) {
  for (let c = 0; c <= 17; c++) {
    for (let d = 1; d <= 17; d++) {
      const leaves = [a,0,c,d];
      const q = lowCoefficients(leaves);
      if (a <= 5 && c <= 5 && d <= 5) {
        assert.deepEqual(q.map(BigInt), specialization(leaves.map(e => e+1)).slice(0,7));
        directChecks++;
      }
      if (c === 0) {
        assert.equal(q[3], indicator(a,1)+indicator(d,1));
        assert.equal(q[4], 4+3*(indicator(a,1)+indicator(d,1))+indicator(a,2)+indicator(d,2));
      } else if (d === 1) {
        assert.deepEqual(q.slice(3,5), [1, 5+Number(a === 1 && c === 1)]);
      } else if (d === 2) {
        assert.deepEqual(q.slice(3,5), [0, 3+Number(a === 1 && c === 1)]);
        if (q[4] === 3) assert(q[5] <= a+c+11);
      } else if (a === 1 && c === 1) {
        assert.deepEqual(q.slice(3,5), [0,3]);
        assert.equal(q[5], d+12+indicator(d,3));
      } else {
        assert.deepEqual(q.slice(3,5), [0,2]);
        assert.equal(q[5], a+c+d+4-defect(a,c,d));
        assert.equal(q[6], predictedQ6(a,c,d), `${leaves} at q^6`);
        assert.equal(variance(leaves)-72*q[6], 20*a*a + (16*(a+c+d)-108)*a
          - 9*(a+c+d)**2 - 300*(a+c+d) + 8*(a+6)*c - 72*correction(a,c,d));
      }
      formulaChecks++;
    }
  }
}

function signature(a,c,d) {
  const leaves = [a,0,c,d];
  return [a+c+d, defect(a,c,d), predictedQ6(a,c,d), variance(leaves)].join(',');
}

function hit(records, x, y) {
  if (x.join(',') === y.join(',')) return;
  const key = [x.join(','), y.join(',')].sort().join('/');
  records.add(key);
}

const largeDefect = new Map();
const largeTies = new Set();
let largeChecks = 0;
for (let a = 1; a <= 28; a++) {
  for (let c = 1; c <= 28-a; c++) {
    for (let d = 3; d <= 28-a-c; d++) {
      if (defect(a,c,d) < 3) continue;
      const key = signature(a,c,d);
      if (largeDefect.has(key)) hit(largeTies, largeDefect.get(key), [a,c,d]);
      else largeDefect.set(key, [a,c,d]);
      largeChecks++;
    }
  }
}
assert.deepEqual([...largeTies], ['3,3,5/3,4,4']);
const separated = [[3,3,5],[3,4,4]].map(([a,c,d]) => specialization([a+1,1,c+1,d+1]));
assert.deepEqual(separated.map(poly => poly[8]), [794n,803n]);

// For K <= 2 the first leaf number is bounded by 5. Each type then gives
// H/4 up to a common polynomial in T as 4*a*T + constant + slope*c.
const smallTypes = [];
for (let a = 1; a <= 5; a++) {
  for (let c = 1; c <= 4; c++) {
    for (let d = 3; d <= 5; d++) {
      if (a === 1 && c === 1) continue;
      const k = defect(a,c,d);
      if (k > 2) continue;
      const ca = indicator(a,1);
      const cb = correction(a,c,d)-ca*c;
      smallTypes.push({ a, c, d, k, ca, cb, freeC: c === 4, freeD: d === 5,
        hSlope: BigInt(2*(a+6)-18*ca), hConstant: BigInt(5*a*a-27*a-18*cb) });
    }
  }
}

// Affine line in T with the denominator explicit.
function coordinate(type) {
  if (!type.freeC) return [0n, BigInt(type.c), 1n];
  if (!type.freeD) return [1n, BigInt(-type.a-type.d), 1n];
  return null;
}

function hLine(type, [m,b,v]) {
  return [4n*BigInt(type.a)*v+type.hSlope*m, type.hConstant*v+type.hSlope*b, v];
}

function sumLine(x, y) {
  return [x[0]*y[2]+y[0]*x[2], x[1]*y[2]+y[1]*x[2], x[2]*y[2]];
}

function scaledQ(type, [m,b,v], total) {
  const a = BigInt(type.a), s = total-a;
  const c = m*total+b, d = s*v-c;
  const factor = 2n*v*v;
  return c*(c-v)+d*(d-v)+factor*(4n*a+3n*s+8n+BigInt(type.cb))
    + 2n*v*BigInt(type.ca)*c;
}

let largestTotalBound = 0n;
function integerRoots(p) {
  const degree = p.findLastIndex(coef => coef !== 0n);
  assert.notEqual(degree,-1,`Identically zero comparison: ${p}`);
  if (degree === 0) return [];
  const abs = n => n < 0n ? -n : n;
  const bound = 1n + p.slice(0,degree).reduce((max, coef) =>
    abs(coef) > max ? abs(coef) : max,0n)/abs(p[degree]);
  if (bound > largestTotalBound) largestTotalBound = bound;
  const results = [];
  for (let total = 1n; total <= bound; total++) {
    if (p.reduceRight((value, coef) => value*total+coef,0n) === 0n) results.push(total);
  }
  return results;
}

function point(type, [m,b,v], total) {
  const numerator = m*total+b;
  if (numerator % v !== 0n) return null;
  const c = numerator / v, d = total-BigInt(type.a)-c;
  if (type.freeC ? c < 4n : c !== BigInt(type.c)) return null;
  if (type.freeD ? d < 5n : d !== BigInt(type.d)) return null;
  assert(Number.isSafeInteger(Number(c)) && Number.isSafeInteger(Number(d)));
  return [type.a, Number(c), Number(d)];
}

function floor(a,b) {
  return a/b - (a % b < 0n ? 1n : 0n);
}

function feasibleTotals(typesAndLines) {
  let low = 1n, high = null;
  const constraints = [];
  for (const [type,[m,b,v]] of typesAndLines) {
    const direction = v < 0n ? -1n : 1n;
    if (type.freeC) constraints.push([direction*m,direction*(b-4n*v)]);
    if (type.freeD) constraints.push([direction*(v-m),direction*(-b-BigInt(type.a+5)*v)]);
  }
  for (const [m,b] of constraints) {
    if (m === 0n && b < 0n) return false;
    if (m > 0n) {
      const lower = -floor(b,m);
      if (lower > low) low = lower;
    }
    if (m < 0n) {
      const upper = floor(b,-m);
      if (high === null || upper < high) high = upper;
    }
  }
  return high === null || low <= high;
}

let smallComparisons = 0;
const smallTies = new Set();
for (const [i,x] of smallTypes.entries()) {
  assert.notEqual(x.hSlope,0n);
  for (const y of smallTypes.slice(i+1)) {
    if (x.k !== y.k) continue;
    smallComparisons++;
    let cx = coordinate(x), cy = coordinate(y);
    assert(cx !== null || cy !== null);
    if (cx === null) {
      const [m,b,v] = hLine(y,cy);
      cx = [m-4n*BigInt(x.a)*v,b-x.hConstant*v,v*x.hSlope];
    }
    if (cy === null) {
      const [m,b,v] = hLine(x,cx);
      cy = [m-4n*BigInt(y.a)*v,b-y.hConstant*v,v*y.hSlope];
    }
    if (!feasibleTotals([[x,cx],[y,cy]])) continue;
    const hy = hLine(y,cy);
    const h = sumLine(hLine(x,cx),[-hy[0],-hy[1],hy[2]]);
    const fixed = [x,y].find(type => !type.freeC && !type.freeD);
    let totals;
    if (fixed) totals = [BigInt(fixed.a+fixed.c+fixed.d)];
    else if (h[0] !== 0n || h[1] !== 0n) totals = integerRoots(h.slice(0,2).reverse());
    else {
      const [q0,q1,q2] = [0n,1n,2n].map(total =>
        scaledQ(x,cx,total)*cy[2]**2n-scaledQ(y,cy,total)*cx[2]**2n);
      totals = integerRoots([2n*q0, 4n*q1-3n*q0-q2, q2-2n*q1+q0]);
    }
    for (const total of totals) {
      const X = point(x,cx,total), Y = point(y,cy,total);
      if (X && Y && signature(...X) === signature(...Y)) hit(smallTies,X,Y);
    }
  }
}
assert.deepEqual([...smallTies], []);

console.log({ formulaChecks, directChecks, largeChecks, largeTies: [...largeTies],
  smallTypes: smallTypes.length, smallComparisons, largestTotalBound, smallTies: [...smallTies] });
