"""Try to extend the exact seventeen-block catalog using only Steiner and sail axioms."""

import argparse
import gzip
from itertools import combinations
import json
from pathlib import Path
import sys

from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
from pysat.solvers import Solver

PUB = Path(__file__).resolve().parent.parent / '.sail-frontier-publish' / 'evidence' / 'paired-neighborhood'
sys.path.insert(0, str(PUB))
from check_rup import check
from seven_pair_catalog import MATES, POINTS, named_catalog, pair, template_edges


def cases():
    for sign, graphs in named_catalog().items():
        signed = template_edges(sign)
        for deleted, packing, _ in graphs:
            red = MATES | {edge for i, edge in enumerate(signed) if not deleted >> i & 1}
            yield sign, deleted, red, packing


def mapping(a, b):
    """An explicit permutation preserving marked pairs, red edges and blue blocks."""
    red_a, pack_a = a[2:]
    red_b, pack_b = b[2:]
    if len(red_a) != len(red_b):
        return None

    def labels(red, packing):
        return [(sum(x in edge for edge in red), sum(x in block for block in packing)) for x in POINTS]

    labels_a, labels_b = labels(red_a, pack_a), labels(red_b, pack_b)
    assigned, used = {}, set()
    order = sorted(range(7), key=lambda i: -sum(labels_a[x][0] for x in (2 * i, 2 * i + 1)))

    def match(k):
        if k == 7:
            if {tuple(sorted(assigned[j] for j in t)) for t in pack_a} == set(pack_b):
                return [assigned[j] for j in POINTS]
            return None
        x = 2 * order[k]
        for y in POINTS:
            if y // 2 in used or labels_a[x] != labels_b[y] or labels_a[x ^ 1] != labels_b[y ^ 1]:
                continue
            if any((pair(u, v) in red_a) != (pair(c, d) in red_b)
                   for u, c in ((x, y), (x ^ 1, y ^ 1)) for v, d in assigned.items()):
                continue
            assigned.update({x: y, x ^ 1: y ^ 1})
            used.add(y // 2)
            answer = match(k + 1)
            if answer is not None:
                return answer
            used.remove(y // 2)
            del assigned[x], assigned[x ^ 1]
        return None

    return match(0)


def representatives():
    chosen = []
    for index, row in enumerate(cases()):
        for entry in chosen:
            image = mapping(row, entry['case'])
            if image is not None:
                entry['copies'].append((index, image))
                break
        else:
            chosen.append(dict(index=index, case=row, copies=[(index, list(POINTS))]))
    return chosen


def formula(n, selected, full, codegree=None, degrees=None, no_clique=False):
    _, _, red, packing = selected
    root = 14
    vertices = range(n)
    outside = range(15, n)
    pool = IDPool()
    ext_pairs = [(x, x + 1) for x in range(15, n, 2)]
    fixed_blocks = [(t, False) for t in packing] + [((x, y, root), True) for x, y in sorted(MATES)]
    fixed_blocks += [((root, x, y), False) for x, y in ext_pairs]
    fixed_pairs = {e for t, _ in fixed_blocks for e in combinations(t, 2)}
    colors = {e: e in red for e in combinations(POINTS, 2)}
    for t, color in fixed_blocks:
        for e in combinations(t, 2):
            if e in colors and colors[e] != color:
                raise ValueError('Inconsistent fixed blocks')
            colors[e] = color
    edge_ids = {e: pool.id() for e in combinations(vertices, 2) if e not in colors}
    f = []
    covers = {e: [] for e in combinations(vertices, 2) if e not in fixed_pairs}

    def observer(t, red_block):
        result = []
        for w in vertices:
            if w in t:
                continue
            spokes = [pair(w, x) for x in t]
            if any(e in colors and colors[e] != red_block for e in spokes):
                continue
            result.append([(-1 if red_block else 1) * edge_ids[e] for e in spokes if e in edge_ids])
        return result

    for triple, color in fixed_blocks:
        f.extend(observer(triple, color))

    for triple in combinations(vertices, 3):
        es = tuple(combinations(triple, 2))
        if any(e in fixed_pairs for e in es):
            continue
        known = {colors[e] for e in es if e in colors}
        for color in (False, True):
            if known and known != {color}:
                continue
            if color and not full and triple[1] >= root:
                continue
            clauses = observer(triple, color)
            if [] in clauses:
                continue
            choice = pool.id()
            for e in es:
                covers[e].append(choice)
                if e in edge_ids:
                    f.append([-choice, (1 if color else -1) * edge_ids[e]])
            f.extend([-choice, *row] for row in clauses)

    for e, choices in covers.items():
        if full or e in colors:
            f.append(choices)
        else:
            f.append([edge_ids[e], *choices])
        f.extend(CardEnc.atmost(choices, bound=1, vpool=pool, encoding=EncType.seqcounter).clauses)

    def ordered(x, y):
        previous = pool.id()
        f.append([previous])
        for k in POINTS:
            u, v = edge_ids[k, x], edge_ids[k, y]
            current = pool.id()
            f.extend(([-previous, -u, v], [-current, previous], [-current, -u, v],
                      [-current, u, -v], [-previous, -u, -v, current], [-previous, u, v, current]))
            previous = current

    if degrees is not None:
        for x in vertices:
            incident = [pair(x, y) for y in vertices if y != x]
            known_red = sum(colors.get(e, False) for e in incident)
            remaining = [edge_ids[e] for e in incident if e in edge_ids]
            lo, hi = (2 * d - known_red for d in degrees)
            if hi < 0 or lo > len(remaining):
                f.append([])
                continue
            if hi < len(remaining):
                f.extend(CardEnc.atmost(remaining, bound=hi, vpool=pool, encoding=EncType.seqcounter).clauses)
            if lo > 0:
                f.extend(CardEnc.atleast(remaining, bound=lo, vpool=pool, encoding=EncType.seqcounter).clauses)

    if codegree is not None:
        for x, y in combinations(range(root + 1), 2):
            color = colors[x, y]
            matches = []
            fixed_matches = 0
            sign = 1 if color else -1
            for z in vertices:
                if z in (x, y):
                    continue
                spokes = [pair(x, z), pair(y, z)]
                if any(e in colors and colors[e] != color for e in spokes):
                    continue
                unresolved = [sign * edge_ids[e] for e in spokes if e in edge_ids]
                if not unresolved:
                    fixed_matches += 1
                elif len(unresolved) == 1:
                    matches.append(unresolved[0])
                else:
                    a, b = unresolved
                    common = pool.id()
                    f.extend(([-a, -b, common], [-common, a], [-common, b]))
                    matches.append(common)
            residual = codegree - fixed_matches
            if residual < 0:
                f.append([])
            elif residual < len(matches):
                f.extend(CardEnc.atmost(matches, bound=residual, vpool=pool, encoding=EncType.seqcounter).clauses)

    if no_clique:
        for color in (False, True):
            sign = -1 if color else 1
            for anchors in combinations(range(root + 1), 4):
                if any(colors[e] != color for e in combinations(anchors, 2)):
                    continue
                for ext in combinations(outside, 2):
                    f.append([sign * edge_ids[e] for e in combinations((*anchors, *ext), 2)
                              if e in edge_ids])
            for anchors in combinations(range(root + 1), 5):
                if any(colors[e] != color for e in combinations(anchors, 2)):
                    continue
                for x in outside:
                    f.append([sign * edge_ids[e] for e in combinations((*anchors, x), 2)
                              if e in edge_ids])
            if any(all(colors[e] == color for e in combinations(anchors, 2))
                   for anchors in combinations(range(root + 1), 6)):
                f.append([])

    for x, y in ext_pairs:
        ordered(x, y)
    for (x, _), (y, _) in zip(ext_pairs, ext_pairs[1:]):
        ordered(x, y)
    return f


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('order', type=int, choices=(31, 33))
    cli.add_argument('--indices', nargs='+', type=int)
    cli.add_argument('--budget', type=int, default=20000)
    cli.add_argument('--full', action='store_true')
    cli.add_argument('--codegree', type=int)
    cli.add_argument('--degrees', type=int, nargs=2)
    cli.add_argument('--no-clique', action='store_true')
    cli.add_argument('--solver', default='cadical195')
    cli.add_argument('--archive', type=Path)
    opt = cli.parse_args()
    reps = representatives()
    print([(a['index'], len(a['copies'])) for a in reps], flush=True)
    for state in reps:
        i = state['index']
        if opt.indices is not None and i not in opt.indices:
            continue
        f = formula(opt.order, state['case'], opt.full, opt.codegree, opt.degrees, opt.no_clique)
        with Solver(name=opt.solver, bootstrap_with=f, with_proof=bool(opt.archive)) as solver:
            solver.conf_budget(opt.budget)
            result = solver.solve_limited()
            print(opt.order, i, len(f), max(abs(v) for c in f for v in c), result, solver.accum_stats(), flush=True)
            if result is False and opt.archive:
                steps = [line for line in solver.get_proof() if not line.startswith('d ')]
                if not steps or steps[-1].strip() != '0':
                    steps.append('0')
                check(f, steps)
                opt.archive.mkdir(exist_ok=True, parents=True)
                (opt.archive / f'n{opt.order}-g{i}.json.gz').write_bytes(gzip.compress(json.dumps(steps).encode()))


if __name__ == '__main__':
    main()
