import assert from "node:assert/strict";
import { specialization } from "./coloring-polynomial.mjs";

const roots = [[1, 0], [1, 1], [0, 1], [-1, 0], [-1, -1], [0, -1]];
const mod = (n, m) => (n % m + m) % m;
const rho = n => roots[mod(n, 6)];
const add = ([a, b], [c, d]) => [a + c, b + d];
const scale = ([a, b], factor) => [a * factor, b * factor];
const equal = (a, b) => a.every((value, i) => value === b[i]);

function phase(s, z, a, weighted = false) {
  const n = a + z + 4;
  const m = s + 4 - a;
  return weighted ? add(scale(rho(n), n), scale(rho(m), m)) : add(rho(n), rho(m));
}

function phaseCondition(s, z, a, next, k) {
  return equal(phase(s, z, next), add(scale(phase(s, z, a), 2), scale(phase(s, z, 4), k - 1)));
}

function lowDifferences(s, z, a, next, k, fiveChange) {
  const x = 2 * a - s;
  const xNext = 2 * next - s + 2 * k;
  const change = xNext - x;
  const squares = xNext * xNext - x * x;
  return [squares + z * change + k * (6 * k + 5 - s - z) + 4 + 2 * fiveChange,
    5 * squares + 3 * z * change + k * (52 * k + 120 - 16 * s - 6 * z)];
}

const all = n => Array.from({ length: n }, (_, i) => i);
const residues24 = all(24);
const discarded = [];

for (const [firstFour, nextFour] of [[0, 1], [1, 0], [1, 1], [1, 2]]) {
  const k = 2 + firstFour - nextFour;
  let checked = 0;
  for (const s of nextFour === 2 ? [10] : residues24) {
    const nextS = s - 2 * k;
    const firstEndpoints = firstFour === 1 ? [4, mod(s - 4, 24)] : residues24;
    const nextEndpoints = nextFour === 2 ? [4] : nextFour === 1 ? [4, mod(nextS - 4, 24)] : residues24;
    for (const z of residues24) {
      for (const a of new Set(firstEndpoints)) {
        const firstMax = firstFour === 1 ? 0 :
          Math.min(1, Number(a === 5) + Number(mod(s - a, 24) === 5));
        for (const next of new Set(nextEndpoints)) {
          const nextMax = nextFour === 2 ? 0 : nextFour === 1 ? Number(mod(nextS - 4, 24) === 5) :
            Number(next === 5) + Number(mod(nextS - next, 24) === 5);
          for (let change = -firstMax; change <= nextMax; change++) {
            checked++;
            const lowEqual = lowDifferences(s, z, a, next, k, change).every(value => mod(value, 24) === 0);
            assert(!(lowEqual && phaseCondition(s, z, a, next, k)));
          }
        }
      }
    }
  }
  discarded.push(checked);
}

const linear = new Map([
  ["0,3,3,5", [-3, 3, 4, 1, 4]],
  ["3,0,3,5", [3, -3, -4, -1, -4]],
  ["2,5,0,4", [-2, 2, 4, 1, -4]],
  ["5,2,0,4", [2, -2, -4, -1, 4]],
  ["3,0,0,5", [-1, 1, 4, -1, -4]],
  ["5,2,3,4", [-2, 2, 4, -1, 4]],
]);
const residues12 = all(12);
const surviving = new Set();
const derivative = (s, z, a, next) => add(phase(s, z, next, true),
  add(scale(phase(s, z, a, true), -2), scale(phase(s, z, 4, true), -1)));

for (const s of residues12) {
  for (const z of residues12) {
    for (const a of residues12) {
      for (const next of residues12) {
        if (!phaseCondition(s, z, a, next, 2)) continue;
        if (lowDifferences(s, z, a, next, 2, 0).some(value => mod(value, 12) !== 0)) continue;
        if (derivative(s, z, a, next).some(value => mod(value, 12) !== 0)) continue;
        surviving.add([s, z, a, next].map(n => mod(n, 6)).join(","));
      }
    }
  }
}
assert.deepEqual([...surviving].sort(), [...linear.keys()].sort());
for (const [residue, weights] of linear) {
  const representatives = residue.split(",").map(Number);
  const tests = [representatives, ...representatives.map((_, i) => representatives.map((value, j) =>
    value + (i === j ? 6 : 0)))];
  for (const values of tests) {
    const predicted = values.reduce((total, value, i) => total + value * weights[i], weights[4]);
    assert.equal(derivative(...values)[0], predicted);
  }
}

const finalCases = [
  { endpoint: null, limit: 1500, numerator: l => 33 * l * l - 104 * l + 663,
    denominator: l => 2 * l * l - 65 * l + 33 },
  { endpoint: null, limit: 1500, numerator: l => 55 * l * l + 116 * l + 541,
    denominator: l => 2 * l * l - 47 * l + 11 },
  { endpoint: 5, limit: 200, numerator: l => 11 * l * l + 82 * l - 121,
    denominator: l => 2 * l * l - 11 * l - 33 },
  { endpoint: 6, limit: 200, numerator: l => 11 * l * l + 116 * l - 55,
    denominator: l => 2 * l * l - 11 * l - 33 },
];

let bounded = 0;
for (const { endpoint, limit, numerator, denominator } of finalCases) {
  const fiveChange = Number(endpoint === 5);
  for (let l = 5; l < limit; l += 2) {
    bounded++;
    const n = numerator(l);
    const d = denominator(l);
    if (d === 0) {
      assert.notEqual(n, 0);
      continue;
    }
    if (n % d !== 0) continue;
    const z = n / d;
    if (z < 3) continue;
    const s = (l * z + 129 - 5 * fiveChange) / 11;
    if (!Number.isInteger(s) || s < 14) continue;
    const t = (13 * s + 3 * z - 167 + 3 * fiveChange) / (l + 1);
    if (!Number.isInteger(t) || t <= 0) continue;
    const a = (2 * s + l + 1 - t) / 4;
    const next = (2 * s - t - l - 9) / 4;
    if (!Number.isInteger(a) || !Number.isInteger(next)) continue;
    if (Math.min(a, s - a, s - 4 - next) < 7) continue;
    if (endpoint === null ? next < 7 : next !== endpoint) continue;
    assert.fail(`Unexcluded bounded tuple ${[l, z, s, t, a, next]}`);
  }
}
assert.equal(bounded, 1692);

const first = [63, 4, 4, 120, 128];
const second = [52, 4, 8, 120, 135];
const firstP = specialization(first.map(e => e + 1));
const secondP = specialization(second.map(e => e + 1));
assert.deepEqual(firstP.slice(7, 12), secondP.slice(7, 12));
function variance(leaves) {
  const x = leaves.map(e => e - 3);
  return x.reduce((sum, a, i) => sum + x.reduce((row, b, j) =>
    row + (-3) ** (4 - Math.abs(i - j)) * a * b, 0), 0);
}
assert.equal(variance(first), variance(second));
function choose(n, k) {
  let value = 1n;
  for (let i = 1; i <= k; i++) value = value * BigInt(n - i + 1) / BigInt(i);
  return value;
}
const evaluation = degree => {
  const result = [0n, 0n];
  for (let n = degree; n < firstP.length; n++) {
    const weight = (firstP[n] - secondP[n]) * choose(n, degree);
    const phase = rho((n - degree) * 2);
    result[0] += weight * BigInt(phase[0]);
    result[1] += weight * BigInt(phase[1]);
  }
  return result;
};
for (let degree = 0; degree <= 5; degree++) assert.deepEqual(evaluation(degree), [0n, 0n]);
assert.notDeepEqual(evaluation(6), [0n, 0n]);

console.log(`Mod-24 exclusions checked ${discarded.join(", ")} residues with endpoint counts.`);
console.log(`${surviving.size} mod-6 phase classes after the mod-12 sixth-jet check; ${bounded} bounded candidates excluded.`);
console.log("An independent spine recurrence confirms one pair with tied low coefficients and fifth-order jet is separated at sixth order.");
