import assert from 'node:assert/strict';

function elongatedBistar(spine, left, right) {
  const n = spine + left + right;
  const neighbors = Array.from({ length: n }, () => []);
  function edge(a, b) {
    neighbors[a].push(b);
    neighbors[b].push(a);
  }
  for (let i = 1; i < spine; i++) edge(i - 1, i);
  for (let i = spine; i < spine + left; i++) edge(0, i);
  for (let i = spine + left; i < n; i++) edge(spine - 1, i);
  return neighbors;
}

function breadthFirst(neighbors, root) {
  const n = neighbors.length;
  const vertices = [root];
  const parent = Array(n).fill(-1);
  const distance = Array(n).fill(-1);
  distance[root] = 0;
  for (let i = 0; i < vertices.length; i++) {
    const v = vertices[i];
    for (const w of neighbors[v]) {
      if (distance[w] !== -1) continue;
      parent[w] = v;
      distance[w] = 1 + distance[v];
      vertices.push(w);
    }
  }
  return { vertices, parent, distance };
}

function distances(neighbors) {
  const n = neighbors.length;
  const counts = Array(n).fill(0n);
  for (let root = 0; root < n; root++) {
    const { distance } = breadthFirst(neighbors, root);
    for (let v = root + 1; v < n; v++) counts[distance[v]]++;
  }
  return counts;
}

function best(costs, counts, excluded) {
  let cost = Infinity;
  let ways = 0n;
  for (let color = 0; color < costs.length; color++) {
    if (color === excluded) continue;
    if (costs[color] < cost) {
      cost = costs[color];
      ways = counts[color];
    } else if (costs[color] === cost) {
      ways += counts[color];
    }
  }
  return [cost, ways];
}

function minimum(neighbors, k) {
  const n = neighbors.length;
  const { vertices, parent } = breadthFirst(neighbors, 0);
  const costs = Array.from({ length: n }, () => Array.from({ length: k }, (_, c) => c));
  const counts = Array.from({ length: n }, () => Array(k).fill(1n));
  for (let i = vertices.length - 1; i > 0; i--) {
    const v = vertices[i];
    const p = parent[v];
    for (let color = 0; color < k; color++) {
      const [cost, ways] = best(costs[v], counts[v], color);
      costs[p][color] += cost;
      counts[p][color] *= ways;
    }
  }
  return best(costs[0], counts[0], -1);
}

const maximumOrder = Number(process.argv[2] ?? 45);
assert(Number.isInteger(maximumOrder) && maximumOrder >= 4);
let graphs = 0;
let comparisons = 0;
for (let n = 4; n <= maximumOrder; n++) {
  const signatures = Array.from({ length: 9 }, () => new Set());
  const powers = Array.from({ length: 9 }, (_, k) =>
    k < 3 ? [] : Array.from({ length: n }, (_, e) => BigInt(k - 1) ** BigInt(e)));
  for (let spine = 2; spine <= n - 2; spine++) {
    for (let p = 1; 2 * p <= n - spine; p++) {
      const s = n - spine - p;
      const neighbors = elongatedBistar(spine, p, s);
      const counts = distances(neighbors);
      const pairedLeaves = BigInt(p * (p - 1) / 2 + s * (s - 1) / 2);
      const sign = spine % 2 === 0 ? -1n : 1n;
      for (let k = 3; k <= 8; k++) {
        const [degree, coefficient] = minimum(neighbors, k);
        if (spine % 2 === 1) {
          assert.equal(degree, (spine + 1) / 2);
          assert.equal(coefficient, 1n);
        } else {
          assert.equal(degree, spine / 2 + Math.min(2, p));
          if (p === 1) assert.equal(coefficient, s === 1 ? 2n : 1n);
          else assert(coefficient >= BigInt(spine));
        }
        const d = BigInt(k - 1), K = BigInt(k), powersOfD = powers[k];
        const distanceAtX = counts.reduce((sum, value, j) =>
          sum + (j % 2 === 0 ? value : -value) * powersOfD[n - 1 - j], 0n);
        const closedForm = (d - BigInt(n) * K) * powersOfD[n - 1]
          + K * K * pairedLeaves * powersOfD[n - 3]
          + (BigInt(p) * K - d) * (BigInt(s) * K - d) * sign * powersOfD[n - spine - 2];
        assert.equal(K * K * distanceAtX, closedForm);
        const key = `${degree},${coefficient},${distanceAtX}`;
        assert(!signatures[k].has(key), `collision at ${n}, ${k}, ${spine}, ${p}, ${s}`);
        signatures[k].add(key);
        comparisons++;
      }
      graphs++;
    }
  }
}
console.log(JSON.stringify({ maximumOrder, colors: [3, 4, 5, 6, 7, 8], graphs, comparisons, collisions: 0 }));
