import assert from 'node:assert/strict';
import { statistics } from './coloring-weight-taylor.mjs';

function valuation3(n) {
  assert.notEqual(n, 0n);
  let exponent = 0;
  while (n % 3n === 0n) {
    n /= 3n;
    exponent++;
  }
  return exponent;
}

let checked = 0;
for (const base of [4, 6, 8, 10]) {
  for (let mark = 1; mark <= 12; mark++) {
    if (mark === base) continue;
    const odd = mark % 2 === 1;
    const coefficient = odd ? BigInt((6 * base - 8) / 4) : BigInt((mark - base) * (13 * base - 12) / 4);
    for (let length = 1; length <= 12; length++) {
      const seen = new Map();
      let constant;
      for (let left = 0; left < length; left++) {
        const right = length - 1 - left;
        const canonical = Math.min(left, right);
        if (mark === 1 && length > 1 && canonical === 0) continue;
        const parts = Array(length).fill(base);
        parts[left] = mark;
        const { taylor, degree } = statistics(parts, -1n);
        const value = taylor[odd ? 1 : 2];
        const location = (-3n) ** BigInt(left) + (-3n) ** BigInt(right);
        const current = value + coefficient * location;
        constant ??= current;
        assert.equal(current, constant, `derivative formula at ${base},${mark},${left},${right}`);
        if (odd) {
          assert.equal(taylor[0], 0n);
          assert.equal(value, BigInt(4 + 3 * base - 6 * mark) * (-3n) ** BigInt(length - 1)
            - coefficient * location);
          assert.equal(valuation3(value), canonical);
          if (canonical > 0) {
            assert.equal(valuation3(value + coefficient * (-3n) ** BigInt(canonical)), Math.max(left, right));
          } else if (mark >= 3) {
            assert.equal(degree, length + Math.floor(length / 2));
          }
        } else {
          assert.equal(taylor[0], -4n * (-3n) ** BigInt(length - 1));
        }
        assert.equal(seen.get(value) ?? canonical, canonical, 'unexpected position collision');
        seen.set(value, canonical);
        checked++;
      }
    }
  }
}
console.log(`Verified ${checked} exact marked-position derivative cases.`);
