"""Cover one exact deletion pattern by its possible internal red packings."""

import argparse
from collections import Counter
import gzip
from itertools import combinations, islice
import json
from pathlib import Path

from target33_tight_b_cert import POINTS, SAIL, template
from target33_tight_b_general_rows import ALL, PAIRS, blue_graph, matrix, replay as replay_rows, solve


HERE = Path(__file__).resolve().parent


def packings(sign, deleted, limit=None):
    blue = blue_graph(sign, deleted)
    completed, _ = template(sign)
    red = [ALL ^ 1 << x ^ blue[x] for x in POINTS]
    triples = [t for t in combinations(POINTS, 3)
               if all(red[x] >> y & 1 for x, y in combinations(t, 2)) and not red[t[0]] & red[t[1]] & red[t[2]]]
    edges = {e: 1 << i for i, e in enumerate(PAIRS)}
    pairs = [sum(edges[e] for e in combinations(t, 2)) for t in triples]
    compatible = [sum(1 << i for i, other in enumerate(pairs) if not places & other) for places in pairs]
    free = [int(all(not completed[x] >> y & 1 for x, y in combinations(t, 2))) for t in triples]
    free_mask = sum(1 << i for i, flag in enumerate(free) if flag)

    def visit(pending, chosen, left, free_left):
        if left == 0:
            if free_left <= 0:
                yield tuple(triples[i] for i in sorted(chosen))
            return
        if pending.bit_count() < left or (pending & free_mask).bit_count() < free_left:
            return
        # Partition the compatibility graph into independent classes. A packing
        # within any prefix of this ordering uses at most one block per class.
        colors, ordered = 0, []
        unused = pending
        while unused:
            colors += 1
            alone = unused
            while alone:
                bit = alone & -alone
                i = bit.bit_length() - 1
                ordered.append((i, colors))
                unused ^= bit
                alone &= ~(bit | compatible[i])
        for i, bound in reversed(ordered):
            if bound < left:
                return
            yield from visit(pending & compatible[i], (*chosen, i), left - 1, free_left - free[i])
            pending ^= 1 << i

    cases = visit((1 << len(triples)) - 1, (), 11 + deleted.bit_count(), 11)
    return sorted(cases if limit is None else islice(cases, limit))


def check(sign, cap, deleted, certificate):
    cover = packings(sign, deleted)
    if len(cover) != len(certificate):
        raise ValueError('wrong internal packing cover size')
    for packing, entry in zip(cover, certificate):
        check_entry(sign, cap, deleted, packing, entry)


def check_entry(sign, cap, deleted, packing, entry):
    kind, payload = entry
    if kind in ('rows', 'matching'):
        replay_rows(matrix(sign, deleted, matching=kind == 'matching', packing=packing), payload)
    elif kind in ('cross', 'complete'):
        from target33_tight_b_cross import build, replay
        replay(build(sign, cap, deleted, complete=kind == 'complete', packing=packing), payload)
    else:
        raise ValueError('unknown packing proof method')


def search_entry(sign, cap, deleted, packing, seconds):
    status, payload = solve(matrix(sign, deleted, packing=packing))
    if status == 'excluded':
        return 'rows', payload
    status, payload = solve(matrix(sign, deleted, matching=True, packing=packing))
    if status == 'excluded':
        return 'matching', payload
    from target33_tight_b_cross import build, refute
    status, payload = refute(build(sign, cap, deleted, packing=packing), seconds)
    if status == 'RUP':
        return 'cross', payload
    status, payload = refute(build(sign, cap, deleted, complete=True, packing=packing), seconds)
    if status == 'RUP':
        return 'complete', payload
    return status, payload


def archive_entry(folder, sign, cap, deleted, packing, index, seconds, replay_only=False):
    path = folder / f'{index}.json.gz'
    if path.is_file() or replay_only:
        entry = json.loads(gzip.decompress(path.read_bytes()))
        check_entry(sign, cap, deleted, packing, entry)
        return entry
    kind, payload = search_entry(sign, cap, deleted, packing, seconds)
    if kind not in ('budget', 'SAT'):
        path.write_bytes(gzip.compress(json.dumps([kind, payload], separators=(',', ':')).encode(), mtime=0))
    return kind, payload


def search_cover(sign, cap, deleted, seconds, limit=160):
    cover = packings(sign, deleted, limit + 1)
    if len(cover) > limit:
        return None
    folder = HERE / 'target33-tight-b-packing-proofs' / f'{sign}-{deleted}'
    folder.mkdir(exist_ok=True, parents=True)
    certificate = []
    for i, packing in enumerate(cover):
        entry = archive_entry(folder, sign, cap, deleted, packing, i, seconds)
        if entry[0] in ('budget', 'SAT'):
            return None
        certificate.append(list(entry))
    return certificate


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('sign', type=int)
    p.add_argument('deleted', type=int)
    p.add_argument('--seconds', type=int, default=25)
    p.add_argument('--replay', action='store_true')
    p.add_argument('--out', type=Path, default=HERE / 'target33-tight-b-packing-proofs')
    p.add_argument('--slice', nargs=2, type=int, default=(0, 1))
    a = p.parse_args()
    part, width = a.slice
    if not 0 <= part < width:
        p.error('require 0 <= part < width')
    cap = json.loads((SAIL / 'neighborhood-zero-blocks.json').read_text())['8'][str(a.sign)]
    cover = packings(a.sign, a.deleted)
    print('internal packings', len(cover), flush=True)
    a.out.mkdir(exist_ok=True)
    folder = a.out / f'{a.sign}-{a.deleted}'
    folder.mkdir(exist_ok=True)
    counts = Counter()
    for i in range(part, len(cover), width):
        kind, payload = archive_entry(folder, a.sign, cap, a.deleted, cover[i], i, a.seconds, a.replay)
        print(i, kind, payload if kind in ('budget', 'SAT') else len(payload), flush=True)
        counts[kind] += 1
    print(dict(counts), flush=True)
    if counts['budget'] or counts['SAT']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
