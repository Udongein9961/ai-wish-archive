import assert from 'node:assert/strict';
import { add, multiplyByColors, specialization, specializationByLastColor } from './coloring-polynomial.mjs';

function multiply(left, right) {
  const product = Array(left.length + right.length - 1).fill(0n);
  for (const [i, a] of left.entries()) {
    for (const [j, b] of right.entries()) product[i + j] += a * b;
  }
  return product;
}

function polynomial(arm, copies, leaves, k) {
  const colors = Array.from({ length: k }, (_, i) => i);
  const fixedArm = specializationByLastColor(arm.toReversed(), k);
  return colors.map((c) => {
    const other = colors.filter((color) => color !== c);
    const allowed = other.map((color) => fixedArm[color]).reduce(add);
    let term = multiplyByColors([1n], [c]);
    for (let i = 0; i < copies; i++) term = multiply(term, allowed);
    for (let i = 0; i < leaves; i++) term = multiplyByColors(term, other);
    return term;
  }).reduce(add);
}

function* armCompositions(order, firstMinimum, lastMinimum) {
  if (order >= lastMinimum) yield [order];
  for (let first = firstMinimum; first <= order - lastMinimum; first++) {
    for (const rest of armCompositions(order - first, firstMinimum, lastMinimum)) {
      yield [first, ...rest];
    }
  }
}

let checked = 0;
let spineComparisons = 0;
const classes = [];
for (const k of [3, 4]) {
  const order = 84;
  const armMinimum = k === 4 ? 1 : 3;
  const tipMinimum = k === 4 ? 2 : 3;
  const minimumExcess = k === 4 ? 10 : 3;
  for (const copies of [2, 3, 4]) {
    const signatures = new Set();
    for (let armOrder = tipMinimum; ; armOrder++) {
      const rest = copies * armOrder;
      const leaves = order - 1 - rest;
      if (leaves < (k - 1) * rest + minimumExcess) break;
      for (const arm of armCompositions(armOrder, armMinimum, tipMinimum)) {
        const row = polynomial(arm, copies, leaves, k);
        assert.equal(row.reduce((sum, c) => sum + c, 0n), BigInt(k) * BigInt(k - 1) ** BigInt(order - 1));
        if (copies === 2) {
          assert.deepEqual(row, specialization([...arm.toReversed(), leaves + 1, ...arm], k));
          spineComparisons++;
        }
        const signature = row.join(',');
        assert(!signatures.has(signature));
        signatures.add(signature);
        checked++;
      }
    }
    classes.push({ colors: k, copies, examples: signatures.size });
  }
}
console.log({ checked, spineComparisons, classes });
