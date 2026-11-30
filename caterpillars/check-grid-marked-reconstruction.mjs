import assert from 'node:assert/strict';
import { specialization } from './coloring-polynomial.mjs';

const first = [0, 1, 5, 6, 7, 9, 10, 13];
const second = [0, 1, 3, 4, 7, 8, 9, 13];

function valuation(value) {
  assert.notEqual(value, 0n);
  let result = 0;
  while (value % 3n === 0n) {
    value /= 3n;
    result++;
  }
  return result;
}

function histogram(word) {
  const row = Array(word.at(-1) + 1).fill(0);
  for (let i = 0; i < word.length; i++) {
    for (let j = i + 1; j < word.length; j++) row[word[j] - word[i]]++;
  }
  return row;
}

function weightedMirror(word, delta) {
  const H = word.at(-1);
  const coefficients = Array(H + 1).fill(0n);
  for (const [i, mark] of word.entries()) {
    const lambda = 6n * delta * BigInt(2*i + 1) - 19n;
    coefficients[mark] += lambda;
    coefficients[H - word[word.length - 1 - i]] += lambda;
  }
  return coefficients;
}

function expand(word, translates, step) {
  return Array.from({ length: translates }, (_, block) =>
    word.map(mark => step * (mark + (word.at(-1) + 1) * block))).flat();
}

let boundaryChecks = 0;
let polynomials = 0;
for (const translates of [1, 2, 3, 5, 10]) {
  for (const delta of [-1n, 1n, 3n, 9n, 11111111n]) {
    const t = translates * first.length;
    let step = 1 + valuation(delta);
    while (BigInt(t) > 3n ** BigInt(step - 1 - valuation(delta))) step++;
    const x = expand(first, translates, step);
    const y = expand(second, translates, step);
    const H = x.at(-1);
    assert.deepEqual(histogram(x), histogram(y));
    const a = weightedMirror(x, delta);
    const b = weightedMirror(y, delta);
    const difference = a.map((coefficient, i) => coefficient - b[i]);
    const degree = difference.findLastIndex(value => value !== 0n);
    assert(2 * degree >= H);
    assert(valuation(difference[degree]) < step);
    const normalized = difference.slice(0, degree + 1).reduce((sum, value, i) =>
      sum + value * (-3n) ** BigInt(degree-i), 0n);
    assert.equal(valuation(normalized), valuation(difference[degree]));
    const margin = Math.floor(H / 2) + 1;
    assert(-margin - 1 - degree + valuation(normalized) < -H + step - 2);
    boundaryChecks++;
    if (translates <= 2 && delta < 5n) {
      const specialized = (word) => {
        const marks = new Set(word.map(mark => mark + margin));
        return specialization(Array.from({ length: H + 1 + 2*margin }, (_, i) =>
          marks.has(i) ? 4 + Number(delta) : 4));
      };
      assert.notDeepEqual(specialized(x), specialized(y));
      polynomials += 2;
    }
  }
}
console.log({ boundaryChecks, polynomials });
