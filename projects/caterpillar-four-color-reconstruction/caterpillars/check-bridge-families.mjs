import assert from "node:assert/strict";

function add(left, right) {
  const sum = Array(Math.max(left.length, right.length)).fill(0n);
  for (let i = 0; i < sum.length; i++) {
    sum[i] = (left[i] ?? 0n) + (right[i] ?? 0n);
  }
  return sum;
}

function multiply(left, right) {
  const product = Array(left.length + right.length - 1).fill(0n);
  for (let i = 0; i < left.length; i++) {
    for (let j = 0; j < right.length; j++) {
      product[i + j] += left[i] * right[j];
    }
  }
  return product;
}

function caterpillarChildren(composition) {
  const order = composition.reduce((sum, part) => sum + part, 0);
  const children = Array.from({ length: order }, () => []);
  let leaf = composition.length;
  for (const [spine, part] of composition.entries()) {
    if (spine + 1 < composition.length) children[spine].push(spine + 1);
    for (let j = 1; j < part; j++) children[spine].push(leaf++);
  }
  return children;
}

// Work on vertex children and retain coefficient vectors, with no matrix formula.
function specialization(composition, colorCount) {
  const children = caterpillarChildren(composition);
  const colors = Array.from({ length: colorCount }, (_, color) => color);
  function colorings(vertex) {
    const descendants = children[vertex].map(colorings);
    return colors.map(color => {
      let counts = [...Array(color).fill(0n), 1n];
      for (const states of descendants) {
        const allowed = states
          .filter((_, childColor) => childColor !== color)
          .reduce(add, [0n]);
        counts = multiply(counts, allowed);
      }
      return counts;
    });
  }
  return colorings(0).reduce(add, [0n]);
}

function check(m, n, middle, equalThird) {
  const prefix = Array(m).fill(3);
  const suffix = Array(n).fill(3);
  const left = [...prefix, 4, ...middle, 5, ...suffix];
  const right = [...prefix, 5, ...middle.toReversed(), 4, ...suffix];
  const compareThird = equalThird ? assert.deepEqual : assert.notDeepEqual;
  compareThird(specialization(left, 3), specialization(right, 3));
  const compareSecond = (m + n) % 2 === 1 ? assert.notDeepEqual : assert.deepEqual;
  compareSecond(specialization(left, 2), specialization(right, 2));
}

let familyChecks = 0;
let distinctSecond = 0;
for (let m = 0; m <= 5; m++) {
  for (let n = 0; n <= 5; n++) {
    const middles = [[3, 3, 3, 3], [2, 2, 4, 4]];
    for (let a = 1; a <= 8; a++) middles.push([a, a, a + 1, a + 1]);
    for (let a = 2; a <= 8; a++) middles.push([a, 2 * a - 3, 2 * a - 3, a]);
    for (const middle of middles) check(m, n, middle, true);
    familyChecks += middles.length;
    if ((m + n) % 2 === 1) distinctSecond += middles.length;
  }
}

let classificationChecks = 0;
for (const [m, n] of [[0, 1], [1, 0], [1, 2], [2, 1]]) {
  for (let a = 1; a <= 6; a++) {
    for (let b = 1; b <= 6; b++) {
      const adjacentEquality = b === a + 1 || (a === 3 && b === 3) || (a === 2 && b === 4);
      check(m, n, [a, a, b, b], adjacentEquality);
      check(m, n, [a, b, b, a], b === 2 * a - 3);
      classificationChecks += 2;
    }
  }
}

console.log(`Verified ${familyChecks} positive cases; ${distinctSecond} have different second specializations.`);
console.log(`Checked ${classificationChecks} positive and negative cases against the classification.`);
