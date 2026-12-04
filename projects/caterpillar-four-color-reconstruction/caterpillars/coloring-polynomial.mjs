export function add(left, right) {
  return Array.from({ length: Math.max(left.length, right.length) },
    (_, i) => (left[i] ?? 0n) + (right[i] ?? 0n));
}

// Multiply by a sum of distinct q-monomials.
export function multiplyByColors(polynomial, exponents) {
  const result = Array(polynomial.length + Math.max(...exponents)).fill(0n);
  for (const exponent of exponents) {
    for (let i = 0; i < polynomial.length; i++) result[i + exponent] += polynomial[i];
  }
  return result;
}

export function specializationByLastColor(parts, k = 4) {
  const colors = Array.from({ length: k }, (_, c) => c);
  let states;
  for (const part of parts) {
    const previous = states;
    states = colors.map(c => {
      const others = colors.filter(color => color !== c);
      const prefix = previous ? others.map(color => previous[color]).reduce(add) : [1n];
      let row = multiplyByColors(prefix, [c]);
      for (let leaf = 1; leaf < part; leaf++) row = multiplyByColors(row, others);
      return row;
    });
  }
  return states;
}

export function specialization(parts, k = 4) {
  return specializationByLastColor(parts, k).reduce(add);
}

export function spineTwoColors(length, oddLeaves, evenLeaves) {
  function term(exponent, a, b) {
    let polynomial = multiplyByColors([1n], [exponent]);
    for (let i = 0; i < a; i++) polynomial = multiplyByColors(polynomial, [0, 2, 3]);
    for (let i = 0; i < b; i++) polynomial = multiplyByColors(polynomial, [0, 1, 3]);
    return polynomial;
  }
  const even = Math.floor(length / 2);
  return add(term(length + even, oddLeaves, evenLeaves), term(2 * length - even, evenLeaves, oddLeaves));
}
