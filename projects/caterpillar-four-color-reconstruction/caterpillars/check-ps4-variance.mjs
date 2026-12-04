import assert from "node:assert/strict";

function combine(states) {
  return states.reduce((sum, state) => ({
    count: sum.count + state.count,
    first: sum.first + state.first,
    second: sum.second + state.second,
    minimum: sum.minimum < state.minimum ? sum.minimum : state.minimum,
  }));
}

// Moments of three times the total coloring weight, computed by conditioning
// on the final spine color. No distance formula is used in this recurrence.
function statistics(parts) {
  const colors = [0, 1, 2, 3];
  let states;
  let order = 0n;
  for (const part of parts) {
    order += part;
    states = colors.map(color => {
      const c = BigInt(color);
      const leafMean = 6n - c;
      const leafVariance = 3n * (14n - c * c) - leafMean * leafMean;
      const offset = 3n * c + (part - 1n) * leafMean;
      const variance = (part - 1n) * leafVariance;
      const previous = states
        ? combine(states.filter((_, i) => i !== color))
        : { count: 1n, first: 0n, second: 0n, minimum: 0n };
      return {
        count: previous.count,
        first: previous.first + previous.count * offset,
        second: previous.second + 2n * offset * previous.first
          + previous.count * (offset * offset + variance),
        minimum: previous.minimum + (color === 0 ? part - 1n : c),
      };
    });
  }
  const { count, first, second, minimum } = combine(states);
  assert.equal(count, 4n * 3n ** BigInt(parts.length - 1));
  assert.equal(2n * first, 9n * order * count);
  assert.equal(minimum, BigInt(parts.length + Math.floor(parts.length / 2)));
  return { order, numerator: count * second - first * first, denominator: 9n * count * count };
}

function distanceExpression(parts, data) {
  const scale = 3n ** BigInt(parts.length - 1);
  const diagonal = parts.reduce((sum, x) => sum + (x - 4n) ** 2n, 0n);
  const constant = 8n * (data.order - BigInt(parts.length)) + diagonal;
  const numerator = scale * (36n * data.numerator - 5n * data.denominator * constant);
  const divisor = 10n * data.denominator;
  assert.equal(numerator % divisor, 0n);
  return numerator / divisor;
}

let markerChecks = 0;
for (let length = 1; length <= 16; length++) {
  for (const base of [3n, 4n, 5n, 6n, 10n]) {
    for (const extra of new Set([3n - base, 0n, 1n, 4n, 20n])) {
      const seen = new Map();
      for (let position = 0; position < length; position++) {
        const parts = Array(length).fill(base);
        parts[position] += extra;
        const data = statistics(parts);
        const value = distanceExpression(parts, data);
        const canonicalPosition = Math.min(position, length - 1 - position);
        if (base === 4n) {
          assert.equal(value, 0n);
        } else if (extra !== 0n && seen.has(value)) {
          assert.equal(seen.get(value), canonicalPosition);
        } else {
          seen.set(value, canonicalPosition);
        }
        markerChecks++;
      }
      if (base !== 4n) assert.equal(seen.size, extra === 0n ? 1 : Math.ceil(length / 2));
    }
  }
}

const choose = [[1n], [1n, 1n], [1n, 2n, 1n], [1n, 3n, 3n, 1n], [1n, 4n, 6n, 4n, 1n]];
const labels = [-3n, -1n, 1n, 3n];
function addMoments(left, right) {
  return left.map((value, k) => value + right[k]);
}

function convolveMoments(left, right) {
  return choose.map((row, k) => row.reduce((sum, binomial, j) =>
    sum + binomial * left[j] * right[k - j], 0n));
}

function colorMoments(label) {
  return choose.map((_, k) => label ** BigInt(k));
}

// Enumerate the centered raw moments up to order four, with integer
// weights 2c - 3 and no covariance or cumulant formula.
function fourthMoment(parts) {
  let prefix;
  for (const part of parts) {
    const previous = prefix;
    prefix = labels.map((label, color) => {
      const allowed = labels.filter(other => other !== label).map(colorMoments).reduce(addMoments);
      let cell = colorMoments(label);
      for (let leaf = 1; leaf < part; leaf++) cell = convolveMoments(cell, allowed);
      if (!previous) return cell;
      return convolveMoments(previous.filter((_, i) => i !== color).reduce(addMoments), cell);
    });
  }
  const [count, , , , fourth] = prefix.reduce(addMoments);
  return { count, fourth };
}

function scaledSum(length, position) {
  let sum = 0n;
  for (let i = 0; i < length; i++) {
    const distance = BigInt(Math.abs(i - position));
    sum += (-1n) ** distance * 3n ** (BigInt(length - 1) - distance);
  }
  return sum;
}

let fourthMomentChecks = 0;
for (let length = 1; length <= 16; length++) {
  const scale = 3n ** BigInt(length - 1);
  for (const extra of [-1, 1, 2, 3, 4, 20]) {
    const d = BigInt(extra);
    const distinct = new Set();
    let reference;
    for (let position = 0; position < length; position++) {
      const parts = Array(length).fill(4);
      parts[position] += extra;
      const { count, fourth } = fourthMoment(parts);
      reference ??= fourth;
      assert.equal(27n * scale * (fourth - reference),
        64n * count * d * (19n - 6n * d) * (scaledSum(length, position) - scaledSum(length, 0)));
      distinct.add(fourth);
      fourthMomentChecks++;
    }
    assert.equal(distinct.size, Math.ceil(length / 2));
  }
}

function checkCodedOrder(exponents) {
  const length = exponents.length;
  const base = 3n ** BigInt(length);
  const parts = exponents.map(e => 4n + base ** BigInt(e));
  const data = statistics(parts);
  const labels = [];
  let sizeDigits = data.order - 4n * BigInt(length);
  for (let k = 0; sizeDigits !== 0n; k++) {
    const digit = sizeDigits % base;
    if (digit === 1n) labels.push(k);
    else assert.equal(digit, 0n);
    sizeDigits /= base;
  }
  assert.deepEqual(labels, exponents.toSorted((a, b) => a - b));

  let value = distanceExpression(parts, data);
  const digits = new Map();
  for (let k = 0; value !== 0n; k++) {
    let digit = (value % base + base) % base;
    if (2n * digit > base) digit -= base;
    if (digit !== 0n) digits.set(k, digit);
    value = (value - digit) / base;
  }

  assert.equal(digits.size, length * (length - 1) / 2);
  for (let i = 0; i < length; i++) {
    for (let j = i + 1; j < length; j++) {
      assert.equal(digits.get(exponents[i] + exponents[j]),
        (-1n) ** BigInt(j - i) * 3n ** BigInt(length - 1 - (j - i)));
    }
  }
}

let codedChecks = 0;
for (let length = 2; length <= 8; length++) {
  const labels = Array.from({ length }, (_, i) => 2 ** i - 1);
  for (let offset = 0; offset < length; offset++) {
    const shifted = [...labels.slice(offset), ...labels.slice(0, offset)];
    checkCodedOrder(shifted);
    checkCodedOrder(shifted.toReversed());
    codedChecks += 2;
  }
}

console.log(`Verified ${markerChecks} single-position cases, including the variance degeneracy at baseline 4.`);
console.log(`Verified ${fourthMomentChecks} single-position cases at baseline 4 against the fourth-moment formula.`);
console.log(`Decoded all distances in ${codedChecks} cases with distinct pairwise sums of exponents.`);
