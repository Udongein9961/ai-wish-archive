const mod = (n, p) => (n % p + p) % p;
const factorPowers = [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]];
const factor = (q, c) => factorPowers[c].reduce((s, d) => s + q ** BigInt(d), 0n);
const derivative = (q, c) => factorPowers[c].filter(d => d > 0)
  .reduce((s, d) => s + BigInt(d) * q ** BigInt(d - 1), 0n);

export function henselUnitPoints(period, prime) {
  const p = BigInt(prime), square = p * p, points = [];
  for (let a = 1n; a < p; a++) {
    const vanishing = factorPowers.flatMap((_, c) => factor(a, c) % p === 0n ? [c] : []);
    if (!vanishing.length) continue;
    // At a nonzero q, colors 0 and 3 share the sole common factor q²+q+1.
    const representative = vanishing.length === 1 ? vanishing[0] :
      vanishing.join() === '0,3' ? 3 : undefined;
    if (representative === undefined || derivative(a, representative) % p === 0n) continue;
    for (let b = 0n; b < p; b++) {
      const q = a + b * p;
      if (factor(q, representative) % square !== 0n) continue;
      const units = factorPowers.map((_, c) => mod(factor(q, c) ** BigInt(period), square));
      if (units.some((v, c) => !vanishing.includes(c) && v % p !== 1n)) break;
      points.push({
        residue: Number(a), lift: Number(q), vanishing,
        colors: factorPowers.map((_, c) => q ** BigInt(c) % p),
        factors: factorPowers.map((_, c) => factor(q, c) % p),
        lambda: units.map((v, c) => vanishing.includes(c) ? 0 : Number((v - 1n) / p)),
      });
      break;
    }
  }
  return points;
}

export function henselLiftRows(leaves, period, prime) {
  const points = henselUnitPoints(period, prime);
  return points.map(({ colors, factors, lambda }) => {
    const p = BigInt(prime);
    let state = colors.map(() => ({ sum: 1n, derivatives: Array(leaves.length).fill(0n) }));
    for (const [i, n] of leaves.entries()) {
      state = colors.map((color, c) => {
        const previous = i === 0 ? state.slice(0, 1) : state.filter((_, j) => j !== c);
        const leaf = factors[c] === 0n ? 0n : factors[c] ** BigInt((n % period + period) % period);
        const local = color * leaf % p;
        const sum = previous.reduce((s, x) => s + x.sum, 0n) * local % p;
        const derivatives = leaves.map((_, j) => j === i ? sum * BigInt(lambda[c]) % p :
          previous.reduce((s, x) => s + x.derivatives[j], 0n) * local % p);
        return { sum, derivatives };
      });
    }
    return leaves.map((_, i) => Number(state.reduce((s, x) => s + x.derivatives[i], 0n) % p));
  });
}
