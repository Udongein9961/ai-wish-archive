import assert from "node:assert/strict";
import { specialization } from "./coloring-polynomial.mjs";

function statistics(parts) {
  const polynomial = specialization(parts);
  const order = BigInt(parts.reduce((sum, part) => sum + part));
  let count = 0n;
  let second = 0n;
  let fourth = 0n;
  let firstAtMinusOne = 0n;
  let secondAtMinusOne = 0n;
  for (const [power, coefficient] of polynomial.entries()) {
    const k = BigInt(power);
    const sign = (-1n) ** k;
    const square = (2n * k - 3n * order) ** 2n;
    count += coefficient;
    second += coefficient * square;
    fourth += coefficient * square * square;
    firstAtMinusOne -= k * sign * coefficient;
    secondAtMinusOne += k * (k - 1n) * sign * coefficient;
  }
  return { order, count, second, fourth, firstAtMinusOne, secondAtMinusOne };
}

function coefficients(d, e, distance) {
  const s = BigInt(distance);
  const scale = 3n ** s;
  const sign = (-1n) ** s;
  const fourthLeft = d * (6n * d - 19n) * scale + e * (12n * d + 6n * e - 19n) * sign;
  const fourthRight = e * (6n * e - 19n) * scale + d * (12n * e + 6n * d - 19n) * sign;
  const oddLeft = (4n + 3n * e) * scale + (8n * s - 4n + 5n * d + 2n * e) * sign;
  const oddRight = (4n + 3n * d) * scale + (8n * s - 4n + 2n * d + 5n * e) * sign;
  return {
    fourthLeft, fourthRight, oddLeft, oddRight, scale, sign,
    linearLeft: d * scale + e * sign,
    linearRight: e * scale + d * sign,
  };
}

function scaledPower(power, target) {
  return (-1n) ** BigInt(power) * 3n ** BigInt(target - power);
}

function positions(length, distance, position, d, e) {
  const outside = length - distance - 1;
  const right = outside - position;
  const lp = scaledPower(position, outside);
  const rp = scaledPower(right, outside);
  const c = coefficients(d, e, distance);
  const fourth = c.fourthLeft * lp + c.fourthRight * rp;
  if (d % 2n === 0n && e % 2n === 0n) {
    return { fourth, derivative: 5n * (c.linearLeft * lp + c.linearRight * rp) };
  }
  if (d % 2n !== 0n && e % 2n !== 0n) {
    return { fourth, derivative: c.oddLeft * lp + c.oddRight * rp };
  }
  const oddPosition = d % 2n !== 0n ? position : position + distance;
  return {
    fourth,
    derivative: -scaledPower(oddPosition, length - 1)
      - scaledPower(length - 1 - oddPosition, length - 1),
  };
}

const deviations = [-1n, 1n, 2n, 3n, 4n, 5n, 6n, 9n];
let checked = 0;
let placementChecks = 0;
for (let length = 2; length <= 10; length++) {
  const scale = 3n ** BigInt(length - 1);
  const spinCount = 4n * scale;
  for (let i = 0; i < deviations.length; i++) {
    for (let j = i + 1; j < deviations.length; j++) {
      const d = deviations[i];
      const e = deviations[j];
      const oddCount = Number(d % 2n !== 0n) + Number(e % 2n !== 0n);
      const signedSpinCount = (-1n) ** BigInt(length - oddCount) * spinCount;
      const signatures = new Set();
      for (let gap = 1; gap < length; gap++) {
        let first;
        for (let left = 0; left + gap < length; left++) {
          const parts = Array(length).fill(4);
          parts[left] += Number(d);
          parts[left + gap] += Number(e);
          const value = statistics(parts);
          const normal = positions(length, gap, left, d, e);
          assert.equal(9n * scale * value.second,
            5n * value.count * (8n * (value.order - BigInt(length)) * scale
              + (d ** 2n + e ** 2n) * scale + 2n * d * e * scaledPower(gap, length - 1)));
          const derivative = oddCount === 1 ? value.firstAtMinusOne : value.secondAtMinusOne;
          const signature = `${value.second}:${value.fourth}:${derivative}`;
          assert(!signatures.has(signature));
          signatures.add(signature);
          if (first) {
            assert.equal(27n * scale * (value.fourth - first.fourth),
              -16n * value.count * (normal.fourth - first.normal.fourth));
            assert.equal(scale * (derivative - first.derivative),
              signedSpinCount * (normal.derivative - first.normal.derivative));
            placementChecks++;
          } else {
            first = { fourth: value.fourth, derivative, normal };
          }
          checked++;
        }
      }
    }
  }
}

let determinants = 0;
for (let d = -1n; d <= 31n; d += 2n) {
  for (let e = d + 2n; e <= 31n; e += 2n) {
    for (let distance = 1; distance <= 40; distance++) {
      const s = BigInt(distance);
      const c = coefficients(d, e, distance);
      const A = 18n * (d * d + d * e + e * e) - 33n * (d + e) - 76n;
      const B = 30n * (d * d + e * e) + 78n * d * e + (48n * s - 119n) * (d + e) - 152n * s + 76n;
      const determinant = c.fourthLeft * c.oddRight - c.fourthRight * c.oddLeft;
      assert.equal(determinant, (d - e) * (c.scale - c.sign) * (A * c.scale + B * c.sign));
      assert.notEqual(determinant, 0n);
      determinants++;
    }
  }
}
console.log(`Checked ${checked} two-deviation caterpillars, ${placementChecks} relative placements, and ${determinants} integer determinants.`);
