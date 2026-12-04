import assert from 'node:assert/strict';
import { add, multiplyByColors } from './coloring-polynomial.mjs';
import { recoverThreeColorProfile } from './check-leaf-amplification-bounds.mjs';
import { profile } from './encoded-color-profile.mjs';

function graph(n, edges) {
  const adjacent = Array.from({ length: n }, () => []);
  for (const [u, v] of edges) {
    adjacent[u].push(v);
    adjacent[v].push(u);
  }
  return adjacent;
}

function treeEdges(n, code) {
  if (n === 1) return [];
  const digits = Array.from({ length: n - 2 }, () => {
    const digit = code % n;
    code = Math.floor(code / n);
    return digit;
  });
  const degrees = Array(n).fill(1);
  for (const v of digits) degrees[v]++;
  const edges = [];
  for (const v of digits) {
    const leaf = degrees.indexOf(1);
    edges.push([leaf, v]);
    degrees[leaf]--;
    degrees[v]--;
  }
  edges.push(degrees.flatMap((d, i) => d === 1 ? [i] : []));
  return edges;
}

const inc = (table, key, count) => table.set(key, (table.get(key) ?? 0n) + count);
const sorted = list => list.sort((a, b) => a - b);
const edgeKey = (a, b) => a < b ? `${a},${b}` : `${b},${a}`;
const two = exponent => 1n << BigInt(exponent);

function markerCounts(records, k) {
  const one = new Map();
  const oneWithThreeOthers = new Map();
  const separate = new Map();
  const together = new Map();
  for (const { sizes, sums, number } of records) {
    if (sizes[2] === 1 && (k === 3 || sizes[3] === 0)) inc(one, sums[2], number);
    if (k === 4 && sizes[3] === 1) {
      inc(oneWithThreeOthers, sums[3], number);
      if (sizes[2] === 1) inc(separate, `${sums[2]},${sums[3]}`, number);
    }
    if (sizes[k-1] === 2) inc(together, sums[k-1], number);
  }
  return { one, oneWithThreeOthers, separate, together };
}

function checkFourTree(adjacent, edges, labels) {
  const n = labels.length;
  const { one, oneWithThreeOthers, separate } = markerCounts(profile(adjacent, labels, 4), 4);
  assert.deepEqual(sorted([...one.keys()]), sorted([...new Set(labels)]));
  if (n <= 2) return;
  const branches = [];
  const leaves = [];
  for (const [label, appearances] of one) {
    const triple = oneWithThreeOthers.get(label);
    const scaled = two(n - 1) * appearances;
    let degree = 1;
    while (degree < n && triple * 4n**BigInt(degree) !== scaled * 3n**BigInt(degree)) degree++;
    assert(degree < n);
    if (degree === 1) leaves.push([label, appearances / 2n]);
    else branches.push([label, degree]);
  }
  const recovered = new Map();
  for (const [index, [u, d]] of branches.entries()) {
    for (const [v, e] of branches.slice(index + 1)) {
      const count = separate.get(`${u},${v}`);
      if (count === two(d+e-2)) inc(recovered, edgeKey(u, v), 1n);
      else assert.equal(count, two(d+e-1));
    }
    for (const [v, multiplicity] of leaves) {
      const count = separate.get(`${u},${v}`);
      const attached = (multiplicity * two(d) - count) / two(d-1);
      if (attached > 0n) inc(recovered, edgeKey(u, v), attached);
    }
  }
  const expected = new Map();
  for (const [u, v] of edges) inc(expected, edgeKey(labels[u], labels[v]), 1n);
  assert.deepEqual(recovered, expected);
}

function checkDegreeCondition(adjacent, labels) {
  const n = labels.length;
  const seen = new Set();
  for (let u = 0; u < n; u++) {
    for (let v = 0; v < u; v++) {
      const key = `${labels[u]+labels[v]},${adjacent[u].length+adjacent[v].length}`;
      if (seen.has(key)) return false;
      seen.add(key);
    }
  }
  const { one, together } = markerCounts(profile(adjacent, labels, 3), 3);
  const degrees = labels.map(w => BigInt(one.get(w).toString(2).length - 1));
  for (let u = 0; u < n; u++) {
    assert.equal(degrees[u], BigInt(adjacent[u].length));
    for (let v = 0; v < u; v++) {
      const mask = 1n << (degrees[u]+degrees[v]-1n);
      const markerSum = together.get(labels[u]+labels[v]) ?? 0n;
      assert.equal((markerSum & mask) === 0n, adjacent[u].includes(v));
    }
  }
  return true;
}

function checkSidonGraphs(groupSizes, k) {
  const groups = groupSizes.flatMap((size, i) => Array(size).fill(i));
  const n = groups.length;
  const labels = Array.from({ length: n }, (_, i) => (2*n*n+1)*(i+1)+(i+1)**2);
  const possibleEdges = groups.flatMap((g, u) => groups.slice(0, u).flatMap((h, v) => g !== h ? [[u,v]] : []));
  for (let mask = 0; mask < 2**possibleEdges.length; mask++) {
    const edges = possibleEdges.filter((_, i) => mask & 2**i);
    const adjacent = graph(n, edges);
    const { one, oneWithThreeOthers, together } = markerCounts(profile(adjacent, labels, k), k);
    const singletons = k === 3 ? one : oneWithThreeOthers;
    assert.deepEqual(sorted([...singletons.keys()]), labels);
    const seen = new Set();
    for (let u = 0; u < n; u++) {
      for (let v = 0; v < u; v++) {
        const sum = labels[u]+labels[v];
        assert(!seen.has(sum));
        seen.add(sum);
        assert.equal(!together.has(sum), adjacent[u].includes(v));
      }
    }
  }
  return 2**possibleEdges.length;
}

function multiply(left, right) {
  const product = Array(left.length + right.length - 1).fill(0n);
  for (let i = 0; i < left.length; i++) {
    if (left[i] === 0n) continue;
    for (let j = 0; j < right.length; j++) product[i+j] += left[i] * right[j];
  }
  return product;
}

function individualVertexPolynomial(children, k) {
  const palette = Array.from({ length: k }, (_, c) => c);
  function visit(v) {
    const subtrees = children[v].map(visit);
    return palette.map(c => {
      let polynomial = multiplyByColors([1n], [c]);
      for (const subtree of subtrees) {
        polynomial = multiply(polynomial, subtree.filter((_, color) => color !== c).reduce(add));
      }
      return polynomial;
    });
  }
  return visit(0).reduce(add);
}

function groupedPolynomial(adjacent, labels, k, lambda) {
  const palette = Array.from({ length: k }, (_, c) => c);
  let polynomial = [0n];
  for (const { E, sizes, number } of profile(adjacent, labels, k)) {
    const exponent = sizes.reduce((sum, size, c) => sum + c*size, 0);
    let term = multiplyByColors([number], [exponent]);
    for (const c of palette) {
      const other = palette.filter(d => d !== c);
      for (let i = 0; i < lambda*E[c]; i++) term = multiplyByColors(term, other);
    }
    polynomial = add(polynomial, term);
  }
  return polynomial;
}

function actualAugmentedTree(adjacent, labels, lambda) {
  const n = labels.length;
  const children = Array.from({ length: n }, () => []);
  function orient(v, previous) {
    for (const u of adjacent[v]) {
      if (u === previous) continue;
      children[v].push(u);
      orient(u, v);
    }
  }
  orient(0, -1);
  for (let v = 0; v < n; v++) {
    for (let i = 0; i < lambda*((n+1)*labels[v]+1); i++) {
      children[v].push(children.length);
      children.push([]);
    }
  }
  return children;
}

let trees = 0;
let degreeCondition = 0;
let repeatedLeaves = 0;
for (let n = 1; n <= 6; n++) {
  for (let code = 0; code < (n <= 2 ? 1 : n**(n-2)); code++) {
    const edges = treeEdges(n, code);
    const adjacent = graph(n, edges);
    const distinct = Array.from({ length: n }, (_, i) => i);
    const repeated = distinct.map(i => adjacent[i].length <= 1 ? i%2 : i+2);
    checkFourTree(adjacent, edges, distinct);
    checkFourTree(adjacent, edges, repeated);
    trees++;
    if (new Set(repeated).size < n) repeatedLeaves++;
    if (checkDegreeCondition(adjacent, distinct)) degreeCondition++;
  }
}

const bipartite = checkSidonGraphs([3, 3], 3);
const threeColorable = checkSidonGraphs([2, 2, 1], 4);
let polynomialChecks = 0;
for (const { n, edges, labels } of [
  { n: 1, edges: [], labels: [0] },
  { n: 3, edges: [[0,1],[1,2]], labels: [1,0,2] },
  { n: 4, edges: [[0,1],[0,2],[0,3]], labels: [2,0,0,1] },
]) {
  const adjacent = graph(n, edges);
  for (const k of [3, 4]) {
    for (const lambda of [1, 2, 3]) {
      const augmented = actualAugmentedTree(adjacent, labels, lambda);
      const actual = individualVertexPolynomial(augmented, k);
      assert.deepEqual(groupedPolynomial(adjacent, labels, k, lambda), actual);
      const low = actual.findIndex(c => c !== 0n);
      assert.equal((low+actual.length-1)/(k-1), augmented.length);
      polynomialChecks++;
    }
  }
}

let decoded = 0;
for (const edges of [[[0,1],[1,2]], [[0,1],[0,2]]]) {
  const adjacent = graph(3, edges);
  const labels = [0,1,2];
  const lambda = 16;
  const augmented = actualAugmentedTree(adjacent, labels, lambda);
  assert.equal(augmented.length, 243);
  const polynomial = individualVertexPolynomial(augmented, 3);
  const records = recoverThreeColorProfile(polynomial, lambda);
  const { one, together } = markerCounts(records, 3);
  const recoveredLabels = sorted([...one.keys()]);
  const recoveredEdges = recoveredLabels.flatMap((u, i) => recoveredLabels.slice(i+1)
    .filter(v => !together.has(u+v)).map(v => edgeKey(u,v)));
  assert.deepEqual(recoveredLabels, labels);
  assert.deepEqual(recoveredEdges.sort(), edges.map(([u,v]) => edgeKey(labels[u], labels[v])).sort());
  decoded++;
}

console.log(JSON.stringify({ trees, repeatedLeaves, degreeCondition, bipartite, threeColorable, polynomialChecks, decoded }));
