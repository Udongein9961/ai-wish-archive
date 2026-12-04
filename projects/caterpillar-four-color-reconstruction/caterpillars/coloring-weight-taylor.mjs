const plus = (x, y) => x.map((v, i) => v + y[i]);

function times(x, y) {
  return [x[0] * y[0], x[0] * y[1] + x[1] * y[0],
    x[0] * y[2] + x[1] * y[1] + x[2] * y[0]];
}

// Taylor coefficients at the specified integer center and the minimum
// exponent, evaluated by a rooted-tree recurrence on individual vertices.
export function statistics(parts, center) {
  const colors = [0, 1, 2, 3];
  const colorWeights = colors.map(c => [center ** BigInt(c),
    c > 0 ? BigInt(c) * center ** BigInt(c - 1) : 0n,
    c > 1 ? BigInt(c * (c - 1) / 2) * center ** BigInt(c - 2) : 0n]);
  const children = parts.map((_, i) => i + 1 < parts.length ? [i + 1] : []);
  parts.forEach((part, i) => {
    for (let count = 1; count < part; count++) {
      children[i].push(children.length);
      children.push([]);
    }
  });
  const rows = Array(children.length);
  const minimum = Array(children.length);
  for (let v = children.length - 1; v >= 0; v--) {
    rows[v] = colorWeights.map((power, color) => children[v].reduce((product, child) =>
      times(product, rows[child].filter((_, c) => c !== color).reduce(plus)), power));
    minimum[v] = colors.map(color => children[v].reduce((sum, child) =>
      sum + Math.min(...minimum[child].filter((_, c) => c !== color)), color));
  }
  return { taylor: rows[0].reduce(plus), degree: Math.min(...minimum[0]) };
}
