// P(u) = X^x Z^z. Low n bits encode x, the next n bits encode z.
// Inputs are lists of distinct labels, after coalescing zero coefficients.
// All routines return a binary basis of the structural support span.
export function parity(x) {
  x ^= x >>> 16;
  x ^= x >>> 8;
  x ^= x >>> 4;
  return (0x6996 >>> (x & 15)) & 1;
}

export function q(u, n) {
  return parity(u & (u >>> n) & ((1 << n) - 1));
}

export class Basis {
  constructor() {
    this.pivots = new Int32Array(32);
    this.rank = 0;
  }
  reduce(u) {
    while (u) {
      const row = this.pivots[31 - Math.clz32(u)];
      if (!row) break;
      u ^= row;
    }
    return u;
  }
  add(u) {
    u = this.reduce(u);
    if (!u) return false;
    this.pivots[31 - Math.clz32(u)] = u;
    this.rank++;
    return true;
  }
  residue(u) {
    let free = 0;
    while (u) {
      const bit = 31 - Math.clz32(u);
      if (this.pivots[bit]) u ^= this.pivots[bit];
      else {
        free |= 1 << bit;
        u ^= 1 << bit;
      }
    }
    return free;
  }
  rows() {
    return Array.from(this.pivots).filter(Boolean);
  }
}

export function affine(labels) {
  const space = new Basis();
  for (const u of labels) space.add(u ^ labels[0]);
  return space;
}

export function pairScan(labels, n) {
  const cap = affine(labels).rank;
  const space = new Basis();
  for (let i = 0; i < labels.length && space.rank < cap; i++) {
    for (let j = i + 1; j < labels.length; j++) {
      const diff = labels[i] ^ labels[j];
      if (!q(diff, n) && space.add(diff) && space.rank === cap) return space;
    }
  }
  return space;
}

function lift(u, n) {
  return u | (1 << (2*n)) | (q(u,n) << (2*n+1));
}

function representatives(labels, n) {
  const lifted = new Basis();
  return labels.filter(u => lifted.add(lift(u, n)));
}

export function skeleton(labels, n) {
  const reps = representatives(labels, n);
  const space = new Basis();
  for (const p of reps) {
    for (const u of labels) {
      if (!q(p ^ u, n)) space.add(p ^ u);
    }
  }
  return space;
}

// Identical cheap full-rank exit for the scan baseline and the adaptive method.
function probe(labels,n) {
  const space = new Basis();
  const limit = Math.min(labels.length,8*n+8);
  for (let i = 0; i < Math.min(3,limit); i++) {
    for (let j = i+1; j < limit; j++) {
      const diff = labels[i] ^ labels[j];
      if (!q(diff,n) && space.add(diff) && space.rank === 2*n) return space;
    }
  }
  return space;
}

export function fastPairs(labels,n) {
  const space = probe(labels,n);
  if (space.rank === 2*n) return space;
  const cap = affine(labels).rank;
  for (let i = 0; i < labels.length && space.rank < cap; i++) {
    for (let j = i+1; j < labels.length; j++) {
      const diff = labels[i] ^ labels[j];
      if (!q(diff,n) && space.add(diff) && space.rank === cap) return space;
    }
  }
  return space;
}

// Every compatible difference lies in W iff no compatible pair crosses
// distinct W-cosets. Test the latter using bilinearity of the lifted form.
export function certifies(labels,n,space) {
  const groups = new Map();
  for (const u of labels) {
    const key = space.residue(u);
    let group = groups.get(key);
    if (!group) {
      group = {basis:new Basis(), reps:[]};
      groups.set(key,group);
    }
    if (group.basis.add(lift(u,n))) group.reps.push(u);
  }
  const previous = new Basis(), reps = [];
  for (const group of groups.values()) {
    for (const u of group.reps) {
      for (const v of reps) if (!q(u ^ v,n)) return false;
    }
    for (const u of group.reps) if (previous.add(lift(u,n))) reps.push(u);
  }
  return true;
}

export function adaptive(labels,n) {
  if (labels.length <= 32) return pairScan(labels,n);
  const space = probe(labels,n);
  if (space.rank === 2*n || certifies(labels,n,space)) return space;
  return skeleton(labels,n);
}

// Competing recognition strategy, specialized to a disjoint union of cliques.
// A negative classification falls back to the exact bit-parallel graph.
export function cliqueScan(labels,n) {
  const groups = [], space = new Basis();
  for (const u of labels) {
    let group = groups.find(g => !q(u ^ g.anchor,n));
    if (!group) {
      group = {anchor:u,basis:new Basis(),reps:[]};
      groups.push(group);
    }
    space.add(group.anchor ^ u);
    if (group.basis.add(lift(u,n))) group.reps.push(u);
  }
  for (let i = 0; i < groups.length; i++) {
    for (let j = 0; j <= i; j++) {
      for (const u of groups[i].reps) {
        for (const v of groups[j].reps) {
          if (q(u ^ v,n) !== Number(i !== j)) return bitGraph(labels,n);
        }
      }
    }
  }
  return space;
}

function dotZX(u,v,n) {
  return parity((u >>> n) & v);
}

// Equal profiles on a lifted basis are identical full adjacency rows.
// Adjacent vertices with different profiles expose an induced 3-vertex path.
export function gramConflict(labels,n) {
  const reps = representatives(labels,n), classes = new Map();
  for (const u of labels) {
    let profile = 0;
    for (let i = 0; i < reps.length; i++)
      if (!q(u ^ reps[i],n)) profile |= 1 << i;
    if (classes.has(profile)) continue;
    for (const [other,v] of classes) {
      if (!q(u ^ v,n)) {
        const diff = profile ^ other;
        return [u,v,reps[31-Math.clz32(diff & -diff)]];
      }
    }
    classes.set(profile,u);
  }
  return null;
}

export function minimumDeletion(labels,coeffs,n,budget,findConflict=gramConflict) {
  if (labels.length !== coeffs.length || !Number.isSafeInteger(budget) || budget < 0 ||
      !Number.isInteger(n) || n < 1 || n > 14 ||
      labels.some(u => !Number.isInteger(u) || u < 0 || u >= 2**(2*n)) ||
      new Set(labels).size !== labels.length || coeffs.some(c => !Number.isFinite(c) || c === 0))
    throw Error('Expected distinct, nonzero finite terms on 1..14 sites and a nonnegative budget');
  const weights = new Map(labels.map((u,i) => [u,Math.abs(coeffs[i])]));
  let best = null, nodes = 0;
  function search(remaining,removed,cost) {
    if (best && cost >= best.cost) return;
    nodes++;
    const conflict = findConflict(remaining,n);
    if (!conflict) {
      best = {removed,cost};
      return;
    }
    if (removed.length >= budget) return;
    const choices = [...new Set(conflict)].sort((a,b) => weights.get(a)-weights.get(b));
    for (const u of choices)
      search(remaining.filter(v => v !== u), [...removed,u], cost+weights.get(u));
  }
  search(labels,[],0);
  return {best,nodes};
}

// Compute adjacency to all lifted representatives simultaneously. The mask
// components summarize paths through previously seen input vertices.
export function packed(labels,n) {
  if (labels.length <= 32) return pairScan(labels,n);
  const space = probe(labels,n);
  if (space.rank === 2*n) return space;
  return packedCore(labels,n,space);
}

export function packedCore(labels,n,space=new Basis()) {
  const reps = representatives(labels,n);
  const bytes = Math.ceil((2*n+2)/8);
  const columns = new Uint32Array(bytes*8);
  const component = new Uint32Array(reps.length);
  reps.forEach((p,i) => {
    const bit = 1 << i;
    component[i] = bit;
    let key = ((p & ((1 << n)-1)) << n) | (p >>> n) |
      ((1 ^ q(p,n)) << (2*n)) | (1 << (2*n+1));
    while (key) {
      columns[31-Math.clz32(key & -key)] |= bit;
      key &= key-1;
    }
  });
  const table = new Uint32Array(bytes*256);
  for (let b = 0; b < bytes; b++) {
    for (let i = 1; i < 256; i++) {
      table[b*256+i] = table[b*256+(i & (i-1))] ^ columns[8*b+31-Math.clz32(i & -i)];
    }
  }
  for (const u of labels) {
    let f = lift(u,n), hits = 0;
    for (let b = 0; b < bytes; b++) {
      hits ^= table[b*256+(f & 255)];
      f >>>= 8;
    }
    const first = 31-Math.clz32(hits & -hits);
    // B(f(u), f(u))=1 and reps span all lifts, so hits is nonzero.
    space.add(u ^ reps[first]);
    let merged = component[first];
    let others = hits & ~merged;
    if (!others) continue;
    while (others) {
      const idx = 31-Math.clz32(others & -others);
      space.add(reps[idx] ^ reps[first]);
      merged |= component[idx];
      others &= ~merged;
    }
    for (let bits = merged; bits; bits &= bits-1) component[31-Math.clz32(bits & -bits)] = merged;
  }
  return space;
}

// Build a reusable plan to evaluate all squared singular values when W
// commutes. Each table slot stores the sign and coordinates of one input.
export function spectrumPlan(labels,n) {
  if (!Number.isInteger(n) || n < 1 || n > 14 ||
      labels.some(u => !Number.isInteger(u) || u < 0 || u >= 2**(2*n)) ||
      new Set(labels).size !== labels.length) throw Error('Expected distinct labels on 1..14 sites');
  const space = packed(labels,n), rows = space.rows();
  for (const a of rows) {
    if (q(a,n) || rows.some(b => dotZX(a,b,n) !== dotZX(b,a,n))) return null;
  }
  const groups = new Map(), size = 1 << rows.length;
  const slots = labels.map(u => {
    const coset = space.residue(u);
    if (!groups.has(coset)) groups.set(coset,groups.size);
    let v = u ^ coset, idx = 0, phase = dotZX(coset,v,n);
    for (let j = rows.length-1; j >= 0; j--) {
      if ((v ^ rows[j]) < v) {
        v ^= rows[j];
        phase ^= dotZX(rows[j],v,n);
        idx |= 1 << j;
      }
    }
    return {group:groups.get(coset),idx,sign:phase ? -1 : 1};
  });
  return {rank:rows.length,multiplicity:2**(n-rows.length), groups:groups.size,
    evaluate(coeffs) {
      if (coeffs.length !== slots.length) throw Error('Coefficient count mismatch');
      const values = new Float64Array(size);
      const filters = Array.from({length:groups.size}, () => new Float64Array(size));
      slots.forEach(({group,idx,sign},i) => { filters[group][idx] = sign*coeffs[i]; });
      for (const taps of filters) {
        walsh(taps);
        for (let i = 0; i < size; i++) values[i] += taps[i]*taps[i];
      }
      return values;
    }};
}

// Bit-parallel BFS on the implicit full graph. Each column of the lift
// encodes 32 vertices per word; a row is an XOR of selected columns.
export function bitGraph(labels, n) {
  const space = new Basis();
  const size = labels.length;
  if (size < 2) return space;
  const words = Math.ceil(size / 32);
  const cols = Array.from({length: 2*n+2}, () => new Uint32Array(words));
  const mask = (1 << n) - 1;
  const keys = labels.map((u, i) => {
    let f = lift(u,n);
    while (f) {
      cols[31-Math.clz32(f & -f)][i >>> 5] |= 1 << (i & 31);
      f &= f-1;
    }
    return ((u & mask) << n) | (u >>> n) | ((1 ^ q(u,n)) << (2*n)) | (1 << (2*n+1));
  });
  const unseen = new Uint32Array(words).fill(0xffffffff);
  if (size % 32) unseen[words-1] = 2 ** (size % 32) - 1;
  let remaining = size;
  const queue = new Int32Array(size);
  const row = new Uint32Array(words);
  for (let root = 0; root < size && remaining; root++) {
    if (!(unseen[root >>> 5] & (1 << (root & 31)))) continue;
    unseen[root >>> 5] ^= 1 << (root & 31);
    remaining--;
    queue[0] = root;
    let tail = 1;
    for (let head = 0; head < tail && remaining; head++) {
      const i = queue[head];
      row.fill(0);
      let key = keys[i];
      while (key) {
        const col = cols[31-Math.clz32(key & -key)];
        for (let w = 0; w < words; w++) row[w] ^= col[w];
        key &= key-1;
      }
      for (let w = 0; w < words; w++) {
        let hits = unseen[w] & row[w];
        unseen[w] ^= hits;
        while (hits) {
          const j = 32*w + 31-Math.clz32(hits & -hits);
          queue[tail++] = j;
          space.add(labels[i] ^ labels[j]);
          remaining--;
          hits &= hits-1;
        }
      }
    }
  }
  return space;
}

export function walsh(values) {
  for (let step = 1; step < values.length; step *= 2) {
    for (let start = 0; start < values.length; start += 2*step) {
      for (let i = start; i < start + step; i++) {
        const a = values[i], b = values[i+step];
        values[i] = a+b;
        values[i+step] = a-b;
      }
    }
  }
}

// Autocorrelation of the support indicator in minimal affine coordinates.
export function xorTransform(labels,n) {
  const rows = affine(labels).rows();
  if (rows.length > 18) return null; // benchmark memory / time limit
  const count = 2 ** rows.length;
  const active = new Float64Array(count);
  const steps = new Int32Array(count);
  const space = new Basis();
  const denseCover = 2*labels.length > count;
  if (!denseCover) {
    for (const u of labels) {
      let v = u ^ labels[0], idx = 0;
      for (let j = rows.length-1; j >= 0; j--) {
        if ((v ^ rows[j]) < v) {
          v ^= rows[j];
          idx |= 1 << j;
        }
      }
      active[idx] = 1;
    }
    walsh(active);
    for (let i = 0; i < count; i++) active[i] *= active[i];
    walsh(active);
  }
  for (let i = 1; i < count && space.rank < rows.length; i++) {
    steps[i] = steps[i & (i-1)] ^ rows[31-Math.clz32(i & -i)];
    if ((denseCover || active[i] > 0) && !q(steps[i],n)) space.add(steps[i]);
  }
  return space;
}
