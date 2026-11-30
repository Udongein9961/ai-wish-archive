// A group records the cardinality and total label of each color class.
export function profile(adjacent, labels, k) {
  const n = labels.length;
  const K = n + 1;
  const states = new Map();
  const colors = Array(n).fill(-1);
  const exponents = Array(k).fill(0);
  function visit(v) {
    if (v === n) {
      const key = exponents.join(',');
      const old = states.get(key);
      if (old) {
        old.number++;
      } else {
        states.set(key, { E: exponents.slice(), sizes: exponents.map(e => e % K),
          sums: exponents.map(e => Math.floor(e / K)), number: 1n });
      }
      return;
    }
    const encoded = K * labels[v] + 1;
    for (let c = 0; c < k; c++) {
      if (adjacent[v].some(u => colors[u] === c)) continue;
      colors[v] = c;
      exponents[c] += encoded;
      visit(v + 1);
      exponents[c] -= encoded;
      colors[v] = -1;
    }
  }
  visit(0);
  return states.values();
}
