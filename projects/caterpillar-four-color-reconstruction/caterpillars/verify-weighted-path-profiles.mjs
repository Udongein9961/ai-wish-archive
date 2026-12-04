import assert from 'node:assert/strict';

function prefixes(parts) {
  const sums = [0];
  for (let i = 0; i < parts.length; i++) {
    sums.push(sums[i] + (i % 2 === 0 ? parts[i] : -parts[i]));
  }
  return sums;
}

function reducedProfile(parts) {
  const n = parts.length, sums = prefixes(parts), S = sums[n];
  const rows = parts.map((weight, i) => {
    const entries = [];
    for (const left of i === 0 ? [1] : [-1, 1]) {
      for (const right of i === n - 1 ? [1] : [-1, 1]) {
        const count = left * (i % 2) + right * ((n % 2) - ((i + 1) % 2));
        const weightDifference = left * sums[i] + right * (S - sums[i + 1]);
        entries.push(`${count}:${weightDifference}`);
      }
    }
    return [weight, entries.sort().join('.')];
  });
  return [n % 2 === 0 ? Math.abs(S) : S, ...rows.sort((a, b) => a[0] - b[0])].join('|');
}

function transitionProfile(parts) {
  const n = parts.length;
  let sums = prefixes(parts);
  if (n % 2 === 0 && sums[n] < 0) {
    parts = parts.toReversed();
    sums = prefixes(parts);
  }
  const S = sums[n];
  const rows = parts.map((weight, i) => {
    if (n % 2 === 1) {
      const source = i % 2 === 0 ? sums[i] : S - sums[i];
      const target = i % 2 === 1 ? sums[i + 1] : S - sums[i + 1];
      return [weight, i % 2, Math.min(source, target), Math.max(source, target)];
    }
    if (S === 0) {
      // Order the two ends by parity, not by traversal direction.
      return i % 2 === 0 ? [weight, sums[i], sums[i + 1]] : [weight, sums[i + 1], sums[i]];
    }
    return [weight, i % 2, sums[i], sums[i + 1]];
  });
  return rows.sort((a, b) => a[0] - b[0]).join('|');
}

function fullProfile(parts) {
  const n = [0, 0, 0], s = [0, 0, 0], counts = new Map();
  function visit(i, previous) {
    if (i === parts.length) {
      const key = [...n, ...s].join(',');
      counts.set(key, (counts.get(key) ?? 0) + 1);
      return;
    }
    for (let c = 0; c < 3; c++) {
      if (c === previous) continue;
      n[c]++;
      s[c] += parts[i];
      visit(i + 1, c);
      n[c]--;
      s[c] -= parts[i];
    }
  }
  visit(0, -1);
  return counts;
}

function checkWitness(a, b, coefficient, countA, countB) {
  const p = fullProfile(a), q = fullProfile(b);
  assert.notDeepEqual(a, b);
  assert.notDeepEqual(a, b.toReversed());
  for (const key of new Set([...p.keys(), ...q.keys()])) {
    if (Number(key.split(',')[2]) <= 1) assert.equal(p.get(key) ?? 0, q.get(key) ?? 0);
  }
  assert.equal(p.get(coefficient), countA);
  assert.equal(q.get(coefficient), countB);
}

function eachCanonical(labels, check) {
  const n = labels.length;
  const permutation = [];
  function visit(used) {
    if (permutation.length === n) {
      if (n === 1 || permutation[0] < permutation[n - 1]) check(permutation);
      return;
    }
    for (let j = 0; j < n; j++) {
      if (used & (1 << j)) continue;
      permutation.push(labels[j]);
      visit(used | (1 << j));
      permutation.pop();
    }
  }
  visit(0);
}

function mirrorSums(parts) {
  return Array.from({ length: Math.ceil(parts.length / 2) }, (_, i) => {
    const j = parts.length - 1 - i;
    return i === j ? parts[i] : parts[i] + parts[j];
  });
}

function reducedCensus(labels) {
  const n = labels.length;
  const seen = new Map();
  let words = 0, tied = 0, evenNonzeroTies = 0, withMirrorSums = 0;
  let firstTie = null;
  eachCanonical(labels, (parts) => {
    words++;
    const signature = reducedProfile(parts);
    const mirror = mirrorSums(parts).join(',');
    const prior = seen.get(signature);
    if (prior) {
      assert.equal(transitionProfile(parts), transitionProfile(prior.parts));
      tied++;
      if (n % 2 === 0 && prefixes(parts)[n] !== 0) evenNonzeroTies++;
      if (firstTie === null) firstTie = [prior.parts, parts.slice()];
      if (mirror !== prior.mirror && !prior.otherMirrors?.has(mirror)) {
        prior.otherMirrors ??= new Set();
        prior.otherMirrors.add(mirror);
        withMirrorSums++;
      }
    } else {
      seen.set(signature, { parts: parts.slice(), mirror });
      withMirrorSums++;
    }
  });
  return { labels, words, reducedClasses: seen.size, withMirrorSums, tied, evenNonzeroTies, firstTie };
}

const modulus = 10000019;
const probes = [[[13, 47, 101], [29, 173, 389]], [[269, 73, 821], [37, 103, 713]]];

function valuesByLabel(n, x, y) {
  const result = [x];
  for (let w = 1; w < n; w++) result.push(result[w - 1].map((z, c) => z * y[c] % modulus));
  return result;
}

function evaluate(parts, weights) {
  let [a, b, c] = weights[parts[0]];
  for (let i = 1; i < parts.length; i++) {
    const [x, y, z] = weights[parts[i]];
    [a, b, c] = [x * (b + c) % modulus, y * (a + c) % modulus, z * (a + b) % modulus];
  }
  return (a + b + c) % modulus;
}

function fullCensus(labels) {
  const n = labels.length;
  const [p, q] = probes.map(([x, y]) => valuesByLabel(n, x, y));
  const seen = new Map();
  let matches = 0;
  eachCanonical(labels, (parts) => {
    const signature = evaluate(parts, p) * modulus + evaluate(parts, q);
    const bucket = seen.get(signature) ?? [];
    for (const prior of bucket) {
      matches++;
      assert.notDeepEqual(fullProfile(parts), fullProfile(prior));
    }
    bucket.push(parts.slice());
    seen.set(signature, bucket);
  });
  return { n, equalResiduePairs: matches, equalFullProfiles: 0 };
}

function convolution(a, b) {
  const p = Array(a.length + b.length - 1).fill(0n);
  a.forEach((x, i) => b.forEach((y, j) => { p[i + j] += x * y; }));
  return p;
}

function mirrorDecoder(length) {
  const tails = [[1n], [2n]];
  for (let i = 2; i < length; i++) {
    const current = tails[i - 1], former = tails[i - 2];
    tails.push(Array.from({ length: Math.max(current.length, former.length + 1) }, (_, j) =>
      (current[j] ?? 0n) + 2n * (former[j - 1] ?? 0n)));
  }
  const basis = Array.from({ length: Math.ceil(length / 2) }, (_, j) =>
    convolution(tails[j], tails[length - 1 - j]));
  const differences = basis.slice(1).map((p, j) =>
    Array.from({ length }, (_, i) => (p[i] ?? 0n) - (basis[j][i] ?? 0n)));
  return function decode(coefficients, total) {
    const residual = coefficients.map((c, i) => c - total * (basis[0][i] ?? 0n));
    const tailsOfMirror = [total];
    for (let j = 0; j < differences.length; j++) {
      const d = differences[j];
      assert.equal(d[j], 2n * (-2n) ** BigInt(j));
      assert.equal(residual[j] % d[j], 0n);
      const b = residual[j] / d[j];
      tailsOfMirror.push(b);
      for (let i = j; i < length; i++) residual[i] -= b * d[i];
    }
    assert(residual.every((x) => x === 0n));
    return tailsOfMirror.map((x, i) => x - (tailsOfMirror[i + 1] ?? 0n));
  };
}

function vertexColorDerivative(parts) {
  const coeffs = Array(parts.length).fill(0n);
  function visit(i, previous, count, sum) {
    if (i === parts.length) {
      if (count > 0) coeffs[count - 1] += sum;
      return;
    }
    for (let c = 0; c < 3; c++) {
      if (c !== previous) visit(i + 1, c, count + (c === 0 ? 1 : 0), sum + (c === 0 ? BigInt(parts[i]) : 0n));
    }
  }
  visit(0, -1, 0, 0n);
  return coeffs;
}

function checkMirrorDecoder() {
  let tested = 0;
  for (let length = 1; length <= 7; length++) {
    const decode = mirrorDecoder(length);
    const labels = [0, 2, 5];
    for (let word = 0; word < 3 ** length; word++) {
      const parts = Array.from({ length }, (_, j) => labels[Math.floor(word / 3 ** j) % 3]);
      const recovered = decode(vertexColorDerivative(parts), parts.reduce((a, b) => a + BigInt(b), 0n));
      assert.deepEqual(recovered, mirrorSums(parts).map(BigInt));
      tested++;
    }
  }
  return tested;
}

checkWitness([1, 2, 5, 6, 7, 4, 3], [1, 2, 7, 6, 5, 4, 3], '2,3,2,6,12,10', 2, 1);
checkWitness([1, 2, 4, 8, 6, 3, 5, 7], [1, 3, 5, 8, 6, 2, 4, 7], '3,3,2,11,15,10', 3, 1);
const palettes = Array.from({ length: 9 }, (_, i) => Array.from({ length: i + 1 }, (_, j) => j));
const extraPalettes = [[1, 2, 4, 6, 7, 9, 12, 15, 18], [1, 2, 3, 5, 8, 13, 21, 34, 55]];
console.log(JSON.stringify({ reduced: palettes.map(reducedCensus), full: palettes.map(fullCensus),
  extraMirrorChecks: extraPalettes.map(reducedCensus), mirrorDecoderChecks: checkMirrorDecoder() }));
