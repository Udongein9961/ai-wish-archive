"""Necessary signing cover for a nine-pair side of profit thirteen at order 33."""

from collections import Counter
from itertools import combinations
from math import factorial
import argparse
import json
from pathlib import Path
import runpy


ROOT = Path(__file__).resolve().parents[2]
SAIL = ROOT / 'sail'
OPTIMUM = runpy.run_path(str(SAIL / 'neighborhood-zero-blocks.py'))['optimum']
OLD = tuple(combinations(range(1, 8), 2))
SPOKES = tuple((i, 8) for i in range(1, 8))
BITS = {e: 1 << i for i, e in enumerate(OLD + SPOKES)}
TRIPLES = tuple(combinations(range(9), 3))
FLAGS = {t: 1 << i for i, t in enumerate(TRIPLES)}
PARITY = [sum(BITS.get(e, 0) for e in combinations(t, 2)) for t in TRIPLES]
FOURS = [sum(FLAGS[t] for t in combinations(q, 3)) for q in combinations(range(9), 4)]
TRIS_AT = [sum(FLAGS[t] for t in TRIPLES if v in t) for v in range(9)]
QUADS_NOT_AT = [
    tuple(sum(FLAGS[t] for t in combinations(q, 3)) for q in combinations(range(9), 4) if v not in q)
    for v in range(9)
]
RED_BITS = {e: 1 << i for i, e in enumerate(combinations(range(18), 2))}
RED_RAYS = tuple(sum(v for e, v in RED_BITS.items() if x in e) for x in range(18))
TRI_EDGE_MASKS = []
for i, j, k in TRIPLES:
    rows = []
    for p, q in ((0, 0), (0, 1), (1, 0), (1, 1)):
        x, y, z = 2 * i, 2 * j + (p ^ 1), 2 * k + (q ^ 1)
        t = (x, y, z)
        u = (x ^ 1, y ^ 1, z ^ 1)
        rows.append(tuple(sum(RED_BITS[e] for e in combinations(points, 2)) for points in (t, u)))
    TRI_EDGE_MASKS.append(rows)


def tri_flags(signs):
    return sum(1 << i for i, pattern in enumerate(PARITY) if (signs & pattern).bit_count() % 2)


def eligible(flags, quads):
    result = flags
    for q in quads:
        if flags & q == q:
            result &= ~q
    return result


def pack(signs, flags):
    return OPTIMUM(items(signs, flags))


def items(signs, flags):
    items = []
    while flags:
        i = (flags & -flags).bit_length() - 1
        flags &= flags - 1
        a, b, c = TRIPLES[i]
        p = bool(signs & BITS.get((a, b), 0))
        q = bool(signs & BITS.get((a, c), 0))
        items.extend(TRI_EDGE_MASKS[i][2 * p + q])
    return items


def candidates():
    old_caps = {int(m): n for m, n in json.loads((SAIL / 'neighborhood-zero-blocks.json').read_text())['8'].items()}
    stats = Counter()
    masks = []
    for old, cap in old_caps.items():
        if cap < 8:
            continue
        if pack(old, eligible(tri_flags(old) & ~TRIS_AT[8], QUADS_NOT_AT[8])) != cap:
            raise ValueError(f'archived eight-pair cap differs for signing {old}')
        for extension in range(128):
            signs = old | (extension << 21)
            stats['generated'] += 1
            flags = tri_flags(signs)
            native = eligible(flags, FOURS)
            if native.bit_count() < 7:
                continue
            stats['native_triangle_count'] += 1
            q_native = pack(signs, native)
            if q_native < 13:
                continue
            stats['native_packing'] += 1
            sample_flags = [eligible(flags & ~TRIS_AT[v], QUADS_NOT_AT[v]) for v in range(8)]
            if cap + sum(2 * fs.bit_count() for fs in sample_flags) < 66:
                continue
            q_samples = (cap, *(pack(signs, fs) for fs in sample_flags))
            if sum(q_samples) < 66:
                continue
            stats['sample_packing'] += 1
            masks.append([signs, q_native, sorted(q_samples)])
    return stats, masks


def vertex_fingerprints(flags, size=9):
    weight = [(flags & stars).bit_count() for stars in TRIS_AT[:size]]
    co = [[0] * size for _ in range(size)]
    for i, t in enumerate(TRIPLES):
        if flags >> i & 1:
            for a, b in combinations(t, 2):
                co[a][b] += 1
                co[b][a] += 1
    return [tuple(sorted((weight[w], co[v][w]) for w in range(size) if w != v)) for v in range(size)]


def equivalent(flags, other, keys, other_keys, count_all=False):
    size = len(keys)
    order = sorted(range(size), key=lambda i: (keys.count(keys[i]), i))
    choices = [[j for j in range(size) if other_keys[j] == keys[i]] for i in order]
    left, right = [], []

    def visit(used):
        at = len(left)
        if at == size:
            return 1
        a = order[at]
        has = [bool(flags & FLAGS[tuple(sorted((a, x, y)))]) for x, y in combinations(left, 2)]
        left.append(a)
        count = 0
        for b in choices[at]:
            if used >> b & 1:
                continue
            if any(t != bool(other & FLAGS[tuple(sorted((b, x, y)))])
                   for t, (x, y) in zip(has, combinations(right, 2))):
                continue
            right.append(b)
            count += visit(used | 1 << b)
            right.pop()
            if count and not count_all:
                break
        left.pop()
        return count

    return visit(0)


def verify_eight_cover():
    old_caps = {int(m): n for m, n in json.loads((SAIL / 'neighborhood-zero-blocks.json').read_text())['8'].items()}
    seen = {}
    mass = 0
    for mask, cap in old_caps.items():
        if not 0 <= mask < 1 << 21:
            raise ValueError(f'outside the normalized eight-pair mask range: {mask}')
        flags = tri_flags(mask) & ~TRIS_AT[8]
        keys = vertex_fingerprints(flags, 8)
        bucket = seen.setdefault(tuple(sorted(keys)), [])
        if any(equivalent(flags, prev, keys, prev_keys) for prev, prev_keys in bucket):
            raise ValueError(f'duplicate switching orbit at {mask}')
        bucket.append((flags, keys))
        aut = equivalent(flags, flags, keys, keys, count_all=True)
        if not aut or factorial(8) % aut:
            raise ValueError(f'invalid orbit stabilizer size at {mask}: {aut}')
        mass += factorial(8) // aut
        if pack(mask, eligible(flags, QUADS_NOT_AT[8])) != cap:
            raise ValueError(f'invalid packing optimum at {mask}')
    if mass != 1 << 21:
        raise ValueError(f'orbit mass is {mass}')
    return {'sign classes': len(old_caps), 'labeled mass': mass,
            'packing cap at least eight': sum(q >= 8 for q in old_caps.values())}


def quotient(rows):
    classes = {}
    for mask, maximum, sample in rows:
        flags = tri_flags(mask)
        keys = vertex_fingerprints(flags)
        bucket = classes.setdefault((maximum, tuple(sample), tuple(sorted(keys))), [])
        for entry in bucket:
            if equivalent(flags, entry[1], keys, entry[2]):
                entry[3].append(mask)
                break
        else:
            bucket.append([mask, flags, keys, [mask], maximum, tuple(sample)])
    return [[mask, maximum, sample, members] for bucket in classes.values()
            for mask, _, _, members, maximum, sample in bucket]


def full_sample_caps(mask):
    native = eligible(tri_flags(mask), FOURS)
    return tuple(pack(mask, native & ~incident) for incident in TRIS_AT)


def refine(classes):
    counts = Counter()
    rows = []
    for row in classes:
        mask, maximum, samples, members = row
        q = full_sample_caps(mask)
        counts['classes'] += 1
        if min(q) < 7:
            continue
        counts['every sample has cap at least seven'] += 1
        if sum(q) < 66:
            continue
        counts['all sample caps sum to at least 66'] += 1
        rows.append([mask, maximum, list(q), members])
    return counts, rows


def endpoint_refine(rows):
    results = []
    stats = Counter()
    for mask, maximum, sample, members in rows:
        stats['classes'] += 1
        clean = items(mask, eligible(tri_flags(mask), FOURS))
        caps = [OPTIMUM([t for t in clean if not t & RED_RAYS[x]]) for x in range(0, 18, 2)]
        if min(caps) < 10:
            continue
        stats['single endpoint cap at least ten'] += 1
        necessary = []
        fails = False
        pair_caps = []
        for x, y in combinations(range(18), 2):
            if x % 2:
                continue  # Global endpoint exchange preserves all intersections.
            can_delete = x // 2 != y // 2 and (x % 2 ^ y % 2) == bool(mask & BITS.get((x // 2, y // 2), 0))
            rays = RED_RAYS[x] | RED_RAYS[y]
            q = OPTIMUM([t for t in clean if not t & rays])
            pair_caps.append([x, y, q])
            if q < 7 - can_delete:
                fails = True
                break
            if q == 6:
                necessary.extend([(x, y), (x ^ 1, y ^ 1)])
        if fails:
            continue
        necessary = list({tuple(sorted(e)) for e in necessary})
        stats['all two-endpoint cuts'] += 1
        if len(necessary) > 12:
            continue
        stats['at most twelve forced deletions'] += 1
        results.append([mask, maximum, sample, members, caps, pair_caps, necessary])
    return stats, results


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify-eight', action='store_true')
    args = parser.parse_args()
    print('eight-pair cover', verify_eight_cover(), flush=True)
    if args.verify_eight:
        raise SystemExit(0)
    counts, rows = candidates()
    print(dict(counts), flush=True)
    print('native caps', sorted(Counter(row[1] for row in rows).items()), flush=True)
    classes = quotient(rows)
    print('switching classes', len(classes), flush=True)
    refined, kept = refine(classes)
    print('native-eligible sample refinements', dict(refined), flush=True)
    endpoint_stats, endpoint_kept = endpoint_refine(kept)
    print('endpoint refinements', dict(endpoint_stats), flush=True)
    receipt = Path(__file__).with_name('target33-nine-signs.json')
    receipt.write_text(json.dumps({'counts': counts, 'masks': rows, 'classes': classes, 'refined': kept,
                                  'endpoint_refined': endpoint_kept}, separators=(',', ':')) + '\n')
