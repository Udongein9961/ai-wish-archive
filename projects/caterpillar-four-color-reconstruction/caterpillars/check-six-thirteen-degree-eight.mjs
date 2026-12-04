import assert from 'node:assert/strict';
import { leadingTerms, verify } from './check-four-long-spine.mjs';

const cutoff = 4;
const minimumNext = 14;
const maximumNext = 24;

function* boundedLeaves(minima, index = 0, prefix = []) {
  if (index === minima.length) {
    yield prefix;
    return;
  }
  const [low, high] = minima[index];
  for (let e = low; e <= high; e++) yield* boundedLeaves(minima, index + 1, [...prefix, e]);
}

const template = leaves => leaves.map(e => e === cutoff ? -2 : e);

function* shortTemplates() {
  const minima = [1, 2, 3, 2, 3, 2].map((m, i) => [m, i === 0 ? m : cutoff]);
  for (const leaves of boundedLeaves(minima)) {
    const [degree, first, next] = leadingTerms(leaves);
    assert.equal(degree, 8);
    assert.equal(first, 1);
    assert(next >= minimumNext);
    if (next <= maximumNext) yield template(leaves);
  }
}

function* longTemplates() {
  const endpoints = Array.from({ length: 13 }, (_, i) => Number(i === 0 || i === 12));
  for (const interiorOne of [1, 3, 5, 7, 9, 11]) {
    const minima = endpoints.map((e, i) => i % 2 === 0 ? [e, cutoff] :
      [Number(i === interiorOne), Number(i === interiorOne)]);
    for (const leaves of boundedLeaves(minima)) {
      const [degree, first, next] = leadingTerms(leaves);
      if (degree !== 8 || first !== 1) continue;
      assert(next <= maximumNext);
      if (next >= minimumNext) yield template(leaves);
    }
  }
  for (const leaves of boundedLeaves(endpoints.map((e, i) => [e, i % 2 === 0 ? e : cutoff]))) {
    const [degree, first, next] = leadingTerms(leaves);
    if (degree !== 8 || first !== 1) continue;
    assert(next <= maximumNext);
    if (next >= minimumNext) yield template(leaves);
  }
}

const report = verify(13, {
  shorterLength: 6, minimum: 8, maximum: 8, cutoff, refineKey: true,
  shortTemplates: [...shortTemplates()], longTemplates: [...longTemplates()], leadingCoefficient: 1,
  onAffine(left, right) {
    assert.fail('Unexpected common key for ' + left.join(',') + ' and ' + right.join(','));
  },
});
assert.equal(report.shorterTypes, 24696);
assert.equal(report.longerTypes, 105046);
assert.equal(report.affineComparisons, 0);
console.log(report);
